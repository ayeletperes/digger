# Split a Digger output table into calls that pass and calls that fail a set of filters, pRESTO style

# This source code, and any executable file compiled or derived from it, is governed by the European Union Public License v. 1.2,
# the English version of which is available here: https://perma.cc/DK5U-NDVE

"""
Filters. The D and J cutoffs were set on rhesus IGH (real vs decoy calls, repertoire support, short vs long assemblies of
the same animal) and checked unchanged on 172 human IGH assemblies against WASP's positional gene calls; the D RSS rescue
and the V ATG exception were added on the human data:
  V  not 'pseudo' and no note listed in V_NOTES; a pseudo call whose only note is "Leader does not start with ATG" passes
     (IGHV3-64*02 starts ACG).
  D  best BLAST hit of the call +- flank nt against the D reference >= d_bits, or an exact match to a reference set
     (<name>_score 100 and <name>_nt_diffs 0), or length >= 10 nt with Digger's RSS likelihood >= d_rss.
  J  best BLAST hit of the call +- flank nt against the J reference >= j_bits.
A V call with a stop codon after the second cysteine (gapped codon 104) is not filtered, but is noted: "Stop codon after
second cysteine". Digger's own stop check stops at codon 104.

Writes <prefix>_pass.csv (Digger's columns), <prefix>_fail.csv (plus fail_filters: every filter the call failed, and
fail_values: the values that failed) and <prefix>_filter_log.tsv (counts, thresholds, checksums).
"""

import argparse
import csv
import hashlib
import os
import subprocess
import sys
import tempfile

from receptor_utils import simple_bio_seq as simple

V_NOTES = ["NONAMER not found", "HEPTAMER not found", "Leader not found", "RSS not found", "Sequence truncated before",
           "Second cysteine not found", "First cysteine not found", "Conserved Trp not found"]
NON_ATG = "Leader does not start with ATG"
STOP_AFTER_CYS = "Stop codon after second cysteine"


def get_parser():
    parser = argparse.ArgumentParser(description='Split a Digger output table into calls that pass and fail the filters')
    parser.add_argument('digger_file', help='Digger output (csv)')
    parser.add_argument('assembly_file', help='the assembly or contigs Digger was run on')
    parser.add_argument('out_prefix', help='prefix for <prefix>_pass.csv, <prefix>_fail.csv and <prefix>_filter_log.tsv')
    parser.add_argument('-d_ref', help='D reference set (needed if the table has D calls)')
    parser.add_argument('-j_ref', help='J reference set (needed if the table has J calls)')
    parser.add_argument('-d_bits', type=float, default=25, help='minimum bit score for a D call (default 25)')
    parser.add_argument('-j_bits', type=float, default=50, help='minimum bit score for a J call (default 50)')
    parser.add_argument('-d_rss', type=float, default=1e-3, help='RSS likelihood that keeps a D call of 10 nt or more (default 1e-3)')
    parser.add_argument('-flank', type=int, default=20, help='nt either side of a D or J call included in its BLAST query (default 20)')
    return parser


def num(x):
    try:
        return float(x)
    except ValueError:
        return None


def best_bits(rows, idx, contigs, ref, flank, tmp, name):
    # best BLAST bit score of each call +- flank against ref; no hit = 0
    bits = {i: 0.0 for i in idx}
    with open(f'{tmp}/{name}.fa', 'w') as fo:
        for i in idx:
            s = contigs[rows[i]['contig']]
            lo, hi = sorted((int(rows[i]['start']), int(rows[i]['end'])))
            fo.write(f'>{i}\n{s[max(0, lo - 1 - flank):min(len(s), hi + flank)]}\n')
    subprocess.run(['makeblastdb', '-in', ref, '-dbtype', 'nucl', '-out', f'{tmp}/{name}'], check=True, stdout=subprocess.DEVNULL)
    hits = subprocess.run(['blastn', '-db', f'{tmp}/{name}', '-query', f'{tmp}/{name}.fa', '-gapopen', '5', '-gapextend', '5',
                           '-penalty', '-1', '-word_size', '7', '-evalue', '100', '-max_target_seqs', '50',
                           '-outfmt', '6 qseqid bitscore'], check=True, capture_output=True, text=True).stdout
    for line in hits.splitlines():
        i, b = line.split('\t')
        bits[int(i)] = max(bits[int(i)], float(b))
    return bits


def filter_calls(digger_file, assembly_file, out_prefix, d_ref=None, j_ref=None, d_bits=25, j_bits=50, d_rss=1e-3, flank=20):
    with open(digger_file, newline='') as fi:
        reader = csv.DictReader(fi)
        cols = reader.fieldnames
        rows = list(reader)

    kind = {i: r['gene_type'][-1:] for i, r in enumerate(rows)}
    unknown = {r['gene_type'] for i, r in enumerate(rows) if kind[i] not in 'VDJ'}
    if unknown:
        sys.exit(f'filter_calls: no filter for gene types {sorted(unknown)}')
    for k, ref, opt in (('D', d_ref, '-d_ref'), ('J', j_ref, '-j_ref')):
        if ref is None and k in kind.values():
            sys.exit(f'filter_calls: the table has {k} calls, so {opt} is needed')

    # reference sets compared by Digger: <name>_match, <name>_score, <name>_nt_diffs (blast_* is BLAST's own match)
    ref_sets = [c[:-len('_match')] for c in cols if c.endswith('_match') and c != 'blast_match']
    contigs = simple.read_fasta(assembly_file)
    bits = {}
    with tempfile.TemporaryDirectory() as tmp:
        for k, ref in (('D', d_ref), ('J', j_ref)):
            idx = [i for i in kind if kind[i] == k]
            if idx:
                bits.update(best_bits(rows, idx, contigs, ref, flank, tmp, k))

    def fails(i, r):
        out = []
        if kind[i] == 'V':
            if r['functional'] == 'pseudo' and r['notes'] != NON_ATG:
                out.append(('V_pseudo', r['notes']))
            hit = [n for n in V_NOTES if n.lower() in r['notes'].lower()]
            if hit:
                out.append(('V_note', ','.join(hit)))
        elif kind[i] == 'D':
            lo, hi = sorted((int(r['start']), int(r['end'])))
            length = hi - lo + 1
            likelihood = num(r['likelihood']) or 0.0
            exact = any(num(r[f'{s}_score']) == 100 and num(r[f'{s}_nt_diffs']) == 0 for s in ref_sets)
            if not (bits[i] >= d_bits or exact or (length >= 10 and likelihood >= d_rss)):
                out.append(('D_bits', f'bits={bits[i]:g},exact=no,length={length},likelihood={likelihood:.3g}'))
        elif bits[i] < j_bits:
            out.append(('J_bits', f'bits={bits[i]:g}'))
        return out

    passed, failed, count, flagged = [], [], {}, 0
    for i, r in enumerate(rows):
        f = fails(i, r)
        if kind[i] == 'V' and '*' in r.get('v-gene_aligned_aa', '')[104:]:
            r['notes'] = f"{r['notes']}, {STOP_AFTER_CYS}" if r['notes'] else STOP_AFTER_CYS
            flagged += 1
        if not f:
            passed.append(r)
            continue
        failed.append({**r, 'fail_filters': ';'.join(x for x, _ in f), 'fail_values': ';'.join(v for _, v in f)})
        for x, _ in f:
            count[x] = count.get(x, 0) + 1
    if len(passed) + len(failed) != len(rows):
        sys.exit('filter_calls: rows in != pass + fail')

    for path, rs, cs in ((f'{out_prefix}_pass.csv', passed, cols), (f'{out_prefix}_fail.csv', failed, cols + ['fail_filters', 'fail_values'])):
        with open(path, 'w', newline='') as fo:
            writer = csv.DictWriter(fo, fieldnames=cs)
            writer.writeheader()
            writer.writerows(rs)

    def sha(fn):
        return hashlib.sha256(open(fn, 'rb').read()).hexdigest() if fn else ''

    log = {'table': os.path.basename(digger_file), 'rows_in': len(rows), 'pass': len(passed), 'fail': len(failed),
           **{f'fail_{x}': count.get(x, 0) for x in ('V_pseudo', 'V_note', 'D_bits', 'J_bits')},
           'stop_after_cys_noted': flagged, 'd_bits': d_bits, 'j_bits': j_bits, 'd_rss': d_rss, 'flank': flank,
           'blastn': subprocess.run(['blastn', '-version'], capture_output=True, text=True).stdout.splitlines()[0],
           'digger_file_sha256': sha(digger_file), 'd_ref_sha256': sha(d_ref), 'j_ref_sha256': sha(j_ref)}
    with open(f'{out_prefix}_filter_log.tsv', 'w') as fo:
        fo.write('\t'.join(log) + '\n' + '\t'.join(str(v) for v in log.values()) + '\n')
    print(f'Filtered {len(rows)} calls: {len(passed)} pass, {len(failed)} fail {count}; {flagged} noted with a stop after the second cysteine')


def main():
    args = get_parser().parse_args()
    filter_calls(args.digger_file, args.assembly_file, args.out_prefix, args.d_ref, args.j_ref,
                 args.d_bits, args.j_bits, args.d_rss, args.flank)


if __name__ == '__main__':
    main()
