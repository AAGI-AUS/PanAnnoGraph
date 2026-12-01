"""Random chromosomes with planted genes (both strands, several exons) and variants, for stress tests."""
import random
from graphbuilder import build_gfa
from panannograph.dna import revcomp

CODONS = [a+b+c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a+b+c not in ("TAA","TAG","TGA")]
def rnd(rng, n): return "".join(rng.choice("ACGT") for _ in range(n))

def make_chromosome(seed, n_genes=40, n_haps=8, n_vars=300, dense=False):
    rng = random.Random(seed)
    seq, genes = "", []
    for gi in range(n_genes):
        seq += rnd(rng, rng.randint(300, 900))                              # spacer
        strand = rng.choice("+-")
        ncds = rng.randint(60, 300)                                          # codons
        cds = "ATG" + "".join(rng.choice(CODONS) for _ in range(ncds)) + rng.choice(["TAA", "TAG", "TGA"])
        n_ex = rng.randint(1, 5)
        cuts = sorted(rng.sample(range(10, len(cds) - 10), n_ex - 1)) if n_ex > 1 else []
        parts = [cds[a:b] for a, b in zip([0] + cuts, cuts + [len(cds)])]
        utr5, utr3 = rnd(rng, rng.randint(20, 80)), rnd(rng, rng.randint(20, 80))
        t_seq, t_exons, t_cds, pos = "", [], [], 0                          # in transcript orientation
        for k, part in enumerate(parts):
            pre = utr5 if k == 0 else ""; post = utr3 if k == len(parts) - 1 else ""
            ex = pre + part + post
            t_exons.append((pos, pos + len(ex))); t_cds.append((pos + len(pre), pos + len(pre) + len(part)))
            t_seq += ex; pos += len(ex)
            if k < len(parts) - 1:
                intr = rnd(rng, rng.randint(40, 200)); t_seq += intr; pos += len(intr)
        L = len(t_seq)
        if strand == "-":
            plus_seq = revcomp(t_seq)
            exons = sorted((L - e, L - s) for s, e in t_exons); cdss = sorted((L - e, L - s) for s, e in t_cds)
        else:
            plus_seq, exons, cdss = t_seq, t_exons, t_cds
        g0 = len(seq)
        genes.append(dict(id=f"G{gi:03d}", strand=strand, start0=g0, end0=g0 + L,
                          exons=[(g0 + a, g0 + b) for a, b in exons], cds=[(g0 + a, g0 + b) for a, b in cdss]))
        seq += plus_seq
    seq += rnd(rng, 500)
    # variants: SNVs mostly, some short indels, spaced out so they never overlap
    variants, pos = [], 200
    while len(variants) < n_vars and pos < len(seq) - 100:
        k = rng.choices(["snv", "ins", "del"], [8, 1, 1])[0]
        if k == "snv": variants.append((pos, 1, rng.choice([c for c in "ACGT" if c != seq[pos]])))
        elif k == "ins": variants.append((pos, 0, rnd(rng, rng.randint(1, 4))))
        else: variants.append((pos, rng.randint(1, 3), ""))
        pos += rng.randint(4, 30) if dense else rng.randint(15, 120)
    pieces = [dict(sample=f"S{i}", hap="0", seqid="chr1", carries={j for j in range(len(variants)) if rng.random() < 0.3}) for i in range(n_haps)]
    return seq, genes, variants, pieces

def gff_for(genes):
    lines = ["##gff-version 3"]
    for g in genes:
        s, e, st = g["start0"] + 1, g["end0"], g["strand"]
        lines.append(f"chr1\tx\tgene\t{s}\t{e}\t.\t{st}\t.\tID={g['id']}")
        lines.append(f"chr1\tx\tmRNA\t{s}\t{e}\t.\t{st}\t.\tID={g['id']}.1;Parent={g['id']}")
        for a, b in g["exons"]: lines.append(f"chr1\tx\texon\t{a+1}\t{b}\t.\t{st}\t.\tParent={g['id']}.1")
        order = g["cds"] if st == "+" else list(reversed(g["cds"])); cum = 0
        for a, b in order:
            lines.append(f"chr1\tx\tCDS\t{a+1}\t{b}\t.\t{st}\t{(3 - cum % 3) % 3}\tParent={g['id']}.1"); cum += b - a
    return "\n".join(lines) + "\n"

def write_chromosome(prefix, seed, n_genes=40, n_vars=300, n_haps=8, dense=False):
    """Writes prefix.gfa / .gff3 / .fa for a random chromosome and returns (genes, variants)."""
    seq, genes, variants, pieces = make_chromosome(seed, n_genes=n_genes, n_haps=n_haps, n_vars=n_vars, dense=dense)
    open(prefix + ".gfa", "w").write(build_gfa(seq, variants, pieces))
    open(prefix + ".gff3", "w").write(gff_for(genes))
    open(prefix + ".fa", "w").write(">chr1\n" + seq + "\n")
    return genes, variants
