#!/usr/bin/env python3
"""Synthetic end-to-end test data and expectations for seg_junctions."""

import os
import random
import subprocess
import sys


def rc(seq):
    comp = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(comp)[::-1]


def rand_dna(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def apply_cs_to_contig(fragment, cs):
    """Apply short-form cs tag to a contig fragment (0-based start)."""
    pos = 0
    i = 0
    out = []
    while i < len(cs):
        c = cs[i]
        i += 1
        if c == ":":
            j = i
            while j < len(cs) and cs[j].isdigit():
                j += 1
            n = int(cs[i:j])
            out.append(fragment[pos : pos + n])
            pos += n
            i = j
        elif c == "+":
            j = i
            while j < len(cs) and cs[j] in "ACGTacgt":
                j += 1
            ins = cs[i:j].upper()
            out.append(ins)
            i = j
        elif c == "-":
            j = i
            while j < len(cs) and cs[j] in "ACGTacgt":
                j += 1
            n = len(cs[i:j])
            pos += n
            i = j
        elif c == "*":
            pos += 1
            i += 1
        else:
            raise ValueError(f"unsupported cs op {c}")
    if pos < len(fragment):
        out.append(fragment[pos:])
    return "".join(out)


def paf_line(qname, qlen, qs, qe, rev, tname, tlen, ts, te, cs):
    flag = "-" if rev else "+"
    return (
        f"{qname}\t{qlen}\t{qs}\t{qe}\t{flag}\t"
        f"{tname}\t{tlen}\t{ts}\t{te}\t0\t0\t255\t"
        f"cs:Z:{cs}"
    )


def write_tables(odir, pieces):
    seg_path = os.path.join(odir, "segments.txt")
    with open(seg_path, "w") as f:
        f.write("segment\tcontig\tstart\tend\n")
        for seg, contig, start, end in pieces:
            f.write(f"{seg}\t{contig}\t{start}\t{end}\n")

    flanks_path = os.path.join(odir, "flanks.txt")
    with open(flanks_path, "w") as f:
        f.write("segment\tside\n")
        for seg, side in [("L", "right"), ("R", "left"), ("L2", "right"), ("R2", "left"),
                          ("L3", "right"), ("R3", "left"), ("L4", "right"), ("R4", "left")]:
            f.write(f"{seg}\t{side}\n")

    middles_path = os.path.join(odir, "middles.txt")
    with open(middles_path, "w") as f:
        f.write("segment\tgroup\tstrand\n")
        f.write("M\tg1\t+\n")
        f.write("M2\tg1\t-\n")
        f.write("M3\tg2\t+\n")


def generate(odir):
    os.makedirs(odir, exist_ok=True)
    rng = random.Random(42)

    L = rand_dna(3000, rng)
    M = rand_dna(2000, rng)
    R = rand_dna(3000, rng)
    L2 = rand_dna(3000, rng)
    R2 = rand_dna(3000, rng)
    X = rand_dna(3000, rng)
    M2 = M
    Y = rand_dna(3000, rng)
    E = rand_dna(3000, rng)
    # M3 starts like R3 and R4 starts like M, so alignments spill 8 bp over a junction
    L3 = rand_dna(3000, rng)
    R3 = rand_dna(3000, rng)
    M3 = R3[:8] + rand_dna(1992, rng)
    L4 = rand_dna(3000, rng)
    R4 = M[:8] + rand_dna(2992, rng)

    contigs = {
        "A": L + M + R,
        "B": L2 + R2,
        "D": X + M2 + Y,
        "E": E,
        "F": L3 + M3 + R3,
        "G": L4 + R4,
    }

    pieces = [
        ("L", "A", 1, 3000),
        ("M", "A", 3001, 5000),
        ("R", "A", 5001, 8000),
        ("L2", "B", 1, 3000),
        ("R2", "B", 3001, 6000),
        ("X", "D", 1, 3000),
        ("M2", "D", 3001, 5000),
        ("Y", "D", 5001, 8000),
        ("L3", "F", 1, 3000),
        ("M3", "F", 3001, 5000),
        ("R3", "F", 5001, 8000),
        ("L4", "G", 1, 3000),
        ("R4", "G", 3001, 6000),
    ]
    write_tables(odir, pieces)

    fa_c = os.path.join(odir, "contigs.fa")
    with open(fa_c, "w") as f:
        for name, seq in contigs.items():
            f.write(f">{name}\n{seq}\n")

    reads = {}
    paf = []

    def add_read(rid, seq):
        reads[rid] = seq

    def add_aln(rid, qs, qe, rev, tname, ts, te, cs):
        qlen = len(reads[rid])
        tlen = len(contigs[tname])
        paf.append(paf_line(rid, qlen, qs, qe, rev, tname, tlen, ts, te, cs))
        frag = contigs[tname][ts:te]
        got = apply_cs_to_contig(frag, cs)
        rseg = reads[rid][qs:qe]
        if rev:
            rseg = rc(rseg)
        if got != rseg:
            raise RuntimeError(f"cs mismatch for {rid}: {cs}")

    # (1) full A forward
    add_read("r1", L + M + R)
    add_aln("r1", 0, 8000, False, "A", 0, 8000, f":{8000}")

    # (2) full A reverse
    add_read("r2", rc(L + M + R))
    add_aln("r2", 0, 8000, True, "A", 0, 8000, f":{8000}")

    # (3) M deleted on A
    m_cs = M.lower()
    add_read("r3", L + R)
    add_aln("r3", 0, 6000, False, "A", 0, 8000, f":3000-{m_cs}:3000")

    # (4) B only flanks
    add_read("r4", L2 + R2)
    add_aln("r4", 0, 6000, False, "B", 0, 6000, ":6000")

    # (5) insertion on B
    add_read("r5", L2 + M + R2)
    add_aln("r5", 0, 8000, False, "B", 0, 6000, f":3000+{m_cs}:3000")

    # (6) reverse insertion on B
    add_read("r6", rc(L2 + M + R2))
    add_aln("r6", 0, 8000, True, "B", 0, 6000, f":3000+{m_cs}:3000")

    # (7) three alignments via D
    add_read("r7", L2 + M + R2)
    add_aln("r7", 0, 3000, False, "B", 0, 3000, ":3000")
    add_aln("r7", 3000, 5000, False, "D", 3000, 5000, ":2000")
    add_aln("r7", 5000, 8000, False, "B", 3000, 6000, ":3000")

    # (8) L+R split on A
    add_read("r8", L + R)
    add_aln("r8", 0, 3000, False, "A", 0, 3000, ":3000")
    add_aln("r8", 3000, 6000, False, "A", 5000, 8000, ":3000")

    # (9) like r7 + trailing alignment on E
    add_read("r9", L2 + M + R2 + E)
    add_aln("r9", 0, 3000, False, "B", 0, 3000, ":3000")
    add_aln("r9", 3000, 5000, False, "D", 3000, 5000, ":2000")
    add_aln("r9", 5000, 8000, False, "B", 3000, 6000, ":3000")
    add_aln("r9", 8000, 11000, False, "E", 0, 3000, ":3000")

    # (10) partial middle
    add_read("r10", L + M[:1000])
    add_aln("r10", 0, 4000, False, "A", 0, 4000, ":4000")

    # (11) L3+R3 split on F, first alignment spills 8 bp into the middle
    add_read("r11", L3 + R3)
    add_aln("r11", 0, 3008, False, "F", 0, 3008, ":3008")
    add_aln("r11", 3000, 6000, False, "F", 5000, 8000, ":3000")

    # (12) three alignments via D, first alignment spills 8 bp into the target flank
    add_read("r12", L4 + M + R4)
    add_aln("r12", 0, 3008, False, "G", 0, 3008, ":3008")
    add_aln("r12", 3000, 5000, False, "D", 3000, 5000, ":2000")
    add_aln("r12", 5000, 8000, False, "G", 3000, 6000, ":3000")

    fq = os.path.join(odir, "reads.fq")
    with open(fq, "w") as f:
        for rid, seq in reads.items():
            f.write(f"@{rid}\n{seq}\n+\n{'I' * len(seq)}\n")

    paf_path = os.path.join(odir, "align.paf")
    with open(paf_path, "w") as f:
        f.write("\n".join(paf) + "\n")

    expected_path = os.path.join(odir, "expected_junctions.tsv")
    cols = [
        "read_id", "seg_src", "side_src", "seg_tgt", "side_tgt", "between", "structure",
        "middle", "group", "group_side_src", "event_length", "n_aln_used", "n_aln_selected",
    ]
    expected = {
        "r1": ("L", "right", "R", "left", "middle", "single", "M", "g1", "left", "0", "1", "1"),
        "r2": ("R", "left", "L", "right", "middle", "single", "M", "g1", "right", "0", "1", "1"),
        "r3": ("L", "right", "R", "left", "deletion", "single", "M", "g1", "left", "2000", "1", "1"),
        "r4": ("L2", "right", "R2", "left", "none", "single", "NA", "NA", "NA", "0", "1", "1"),
        "r5": ("L2", "right", "R2", "left", "insertion", "single", "NA", "NA", "NA", "2000", "1", "1"),
        "r6": ("R2", "left", "L2", "right", "insertion", "single", "NA", "NA", "NA", "2000", "1", "1"),
        "r7": ("L2", "right", "R2", "left", "middle", "split", "M2", "g1", "right", "0", "3", "3"),
        "r8": ("L", "right", "R", "left", "none", "split", "NA", "NA", "NA", "0", "2", "2"),
        "r9": ("L2", "right", "R2", "left", "middle", "split", "M2", "g1", "right", "0", "3", "4"),
        "r11": ("L3", "right", "R3", "left", "none", "split", "NA", "NA", "NA", "0", "2", "2"),
        "r12": ("L4", "right", "R4", "left", "middle", "split", "M2", "g1", "right", "0", "3", "3"),
    }
    with open(expected_path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for rid in sorted(expected.keys()):
            row = (rid,) + expected[rid]
            f.write("\t".join(row) + "\n")

    return {
        "contigs": fa_c,
        "reads": fq,
        "paf": paf_path,
        "segments": os.path.join(odir, "segments.txt"),
        "flanks": os.path.join(odir, "flanks.txt"),
        "middles": os.path.join(odir, "middles.txt"),
        "expected": expected_path,
        "m_seq": M,
    }


def load_junction_map(path):
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {h: i for i, h in enumerate(header)}
        out = {}
        for line in f:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            key = tuple(fields[idx[c]] for c in [
                "read_id", "seg_src", "side_src", "seg_tgt", "side_tgt", "between", "structure",
                "middle", "group", "group_side_src", "event_length", "n_aln_used", "n_aln_selected",
            ])
            rid = fields[idx["read_id"]]
            out.setdefault(rid, []).append(key)
        return out


def main():
    if len(sys.argv) != 3:
        print(f"usage: {sys.argv[0]} <generate_dir> <run_dir>", file=sys.stderr)
        sys.exit(2)

    gen_dir = sys.argv[1]
    run_dir = sys.argv[2]
    paths = generate(gen_dir)

    alntools = os.environ.get("ALNTOOLS", "alntools")
    aln_path = os.path.join(run_dir, "test.aln")
    os.makedirs(run_dir, exist_ok=True)

    subprocess.check_call([
        alntools, "construct",
        "-ifn_paf", paths["paf"],
        "-ifn_reads", paths["reads"],
        "-ifn_contigs", paths["contigs"],
        "-verify", "T",
        "-ofn", aln_path,
    ])

    out_j = os.path.join(run_dir, "junction_out")
    os.makedirs(out_j, exist_ok=True)
    subprocess.check_call([
        alntools, "seg_junctions",
        "-ifn_aln", aln_path,
        "-ifn_segments", paths["segments"],
        "-ifn_flanks", paths["flanks"],
        "-ifn_middles", paths["middles"],
        "-odir", out_j,
        "-side_length", "1000",
        "-side_margin", "100",
        "-min_event_length", "100",
    ])

    got = load_junction_map(os.path.join(out_j, "junctions.txt"))
    with open(paths["expected"]) as f:
        header = f.readline()
        expected_rows = []
        for line in f:
            expected_rows.append(tuple(line.rstrip("\n").split("\t")))

    cases = []
    ok = True
    for row in expected_rows:
        rid = row[0]
        match = False
        if rid in got:
            for g in got[rid]:
                if g[1:] == tuple(row[1:]):
                    match = True
                    break
        cases.append((rid, "pass" if match else "fail"))
        if not match:
            ok = False
            print(f"FAIL {rid}: expected {row[1:]}, got {got.get(rid)}")

    # r10 must have no rows
    if "r10" in got:
        ok = False
        cases.append(("r10", "fail"))
        print("FAIL r10: unexpected junction row")
    else:
        cases.append(("r10", "pass"))

    # fasta check for r5 insertion
    ins_path = os.path.join(out_j, "insertions.fasta")
    m_seq = paths["m_seq"].upper()
    ins_by_id = {}
    with open(ins_path) as f:
        cur = None
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                cur = ln[1:]
                ins_by_id[cur] = ""
            elif cur is not None:
                ins_by_id[cur] += ln
    if ins_by_id.get("r5|1") == m_seq and ins_by_id.get("r6|1") == m_seq.upper():
        cases.append(("r5_fasta", "pass"))
        cases.append(("r6_fasta", "pass"))
    else:
        ok = False
        cases.append(("r5_fasta", "pass" if ins_by_id.get("r5|1") == m_seq else "fail"))
        cases.append(("r6_fasta", "pass" if ins_by_id.get("r6|1") == m_seq else "fail"))
        print(f"FAIL fasta: r5={ins_by_id.get('r5|1', '')[:20]}... r6={ins_by_id.get('r6|1', '')[:20]}...")

    print("case results:")
    for name, status in cases:
        print(f"  {name}: {status}")

    if not ok:
        sys.exit(1)
    print("test_seg_junctions passed")


if __name__ == "__main__":
    main()