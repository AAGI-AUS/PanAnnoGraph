import shutil

from panannograph.cli import main


def run(capsys, *argv):
    rc = main(list(map(str, argv)))
    out = capsys.readouterr()
    return rc, out.out, out.err


def test_inspect_toy(capsys, toy):
    rc, out, _ = run(capsys, "inspect", toy["gfa"], "--gff", toy["gff3"])
    assert rc == 0
    assert "S=43  L=57  W=6  P=0" in out and "exact: chr1" in out and "LENGTH MISMATCH" not in out


def test_inspect_flags_wrong_declared_length(capsys, toy, tmp_path):
    p = tmp_path / "bad.gfa"
    p.write_text(open(toy["gfa"]).read().replace("\t0\t223\t>1>2", "\t0\t999\t>1>2", 1))
    rc, out, _ = run(capsys, "inspect", p)
    assert rc == 2 and "LENGTH MISMATCH declared 999 vs computed 223" in out


def test_inspect_name_mismatch_is_reported(capsys, toy, tmp_path):
    g = tmp_path / "Chr1.gff3"
    g.write_text(open(toy["gff3"]).read().replace("chr1\t", "Chr1\t"))
    rc, out, _ = run(capsys, "inspect", toy["gfa"], "--gff", g)
    assert rc == 0 and "normalised" in out
    g.write_text(open(toy["gff3"]).read().replace("chr1\t", "chrX\t"))
    rc, out, _ = run(capsys, "inspect", toy["gfa"], "--gff", g)
    assert rc == 2 and "NOT FOUND" in out


def test_inspect_graph_without_walks(capsys, tmp_path):
    p = tmp_path / "rgfa.gfa"
    p.write_text("S\ts1\tACGT\tLN:i:4\nS\ts2\tGG\nL\ts1\t+\ts2\t+\t0M\n")
    rc, out, _ = run(capsys, "inspect", p)
    assert rc == 2 and "no W or P lines" in out


def test_overlap_both_strands_match_fasta(capsys, toy):
    for gene in ("TOY_gA", "TOY_gB"):
        rc, out, _ = run(capsys, "overlap", toy["gfa"], toy["gff3"], "--feature", gene, "--ref-sample", "REF",
                         "--ref-fasta", toy["fa"])
        assert rc == 0, out
        assert "!= FASTA" not in out and out.count("== FASTA") >= 5


def test_overlap_detects_a_wrong_fasta(capsys, toy, tmp_path):
    fa = tmp_path / "bad.fa"
    ref = open(toy["fa"]).read().splitlines()
    seq = list(ref[1])
    seq[60] = "A" if seq[60] != "A" else "C"
    fa.write_text(ref[0] + "\n" + "".join(seq) + "\n")
    rc, out, _ = run(capsys, "overlap", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF", "--ref-fasta", fa)
    assert rc == 2 and "!= FASTA" in out and "first difference" in out


def test_overlap_errors(capsys, toy):
    rc, _, err = run(capsys, "overlap", toy["gfa"], toy["gff3"], "--feature", "TOY_gA")
    assert rc == 2 and "--ref-sample is required" in err and "REF#0" in err
    rc, _, err = run(capsys, "overlap", toy["gfa"], toy["gff3"], "--feature", "NOPE", "--ref-sample", "REF")
    assert rc == 2 and "not found" in err
    rc, _, err = run(capsys, "overlap", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "GHOST")
    assert rc == 2 and "no walk of sample 'GHOST'" in err
    rc, _, err = run(capsys, "inspect", "does_not_exist.gfa")
    assert rc == 2 and "file not found" in err


def test_subset_then_overlap_on_the_subset(capsys, toy, gen, tmp_path):
    out = tmp_path / "mini"
    rc, text, _ = run(capsys, "subset", toy["gfa"], toy["gff3"], "--ref-sample", "REF", "--feature", "TOY_gA",
                      "--feature", "TOY_gB", "--flank", "5", "--outdir", out, "--quiet")
    assert rc == 0
    for name in ("TOY_gA", "TOY_gB"):
        d = out / name
        assert (d / "mini.gfa").exists() and (d / "mini.gff3").exists() and (d / "README.md").exists()
        rc, text, _ = run(capsys, "overlap", d / "mini.gfa", d / "mini.gff3", "--feature", name, "--ref-sample", "REF",
                          "--ref-fasta", toy["fa"])
        assert rc == 0, text
    # every haplotype piece spells the right stretch of its own haplotype
    import re
    for line in open(out / "TOY_gA" / "mini.gfa"):
        f = line.rstrip("\n").split("\t")
        if f[0] == "W":
            seqs = {l.split("\t")[1]: l.split("\t")[2] for l in open(out / "TOY_gA" / "mini.gfa") if l[0] == "S"}
            from panannograph.dna import revcomp
            text = "".join(seqs[s] if o == ">" else revcomp(seqs[s]) for o, s in re.findall(r"([<>])(\d+)", f[6]))
            full = gen.REF if f[1] == "REF" else gen.apply_variants(f[1])
            full = gen.rc(full) if f[1] == "ALT3" else full
            assert full[int(f[4]) : int(f[5])] == text, f[1]
    # the mini graph is smaller than the original
    assert len(open(out / "TOY_gA" / "mini.gfa").read()) < len(open(toy["gfa"]).read())


def test_subset_carries_all_haplotypes_and_flags_nothing_on_toy(capsys, toy, tmp_path):
    out = tmp_path / "m"
    run(capsys, "subset", toy["gfa"], toy["gff3"], "--ref-sample", "REF", "--feature", "TOY_gA", "--flank", "30",
        "--outdir", out, "--quiet")
    readme = (out / "TOY_gA" / "README.md").read_text()
    assert "6 walks from 6 samples" in readme and "Warnings" not in readme


def test_inspect_prints_reference_from_header(capsys, toy, tmp_path):
    rc, out, _ = run(capsys, "inspect", toy["gfa"])
    assert rc == 0 and "Reference sample (header RS tag): REF" in out and "use it as --ref-sample" in out
    p = tmp_path / "ghost.gfa"
    p.write_text(open(toy["gfa"]).read().replace("RS:Z:REF", "RS:Z:GHOST", 1))
    rc, out, _ = run(capsys, "inspect", p)
    assert "NOT among the walks' samples: GHOST" in out


def test_subset_keeps_the_header_and_is_quiet_about_empty_walks(capsys, toy, tmp_path):
    out = tmp_path / "m"
    rc, text, err = run(capsys, "subset", toy["gfa"], toy["gff3"], "--ref-sample", "REF", "--feature", "TOY_gA",
                        "--flank", "5", "--outdir", out)
    assert rc == 0
    assert open(out / "TOY_gA" / "mini.gfa").readline().rstrip("\n") == "H\tVN:Z:1.1\tRS:Z:REF"
    assert "scanned 6 walks; 6 pass through" in err and err.count("hit:") == 6


def test_subset_copies_gff3_lines_unchanged(capsys, toy, tmp_path):
    original = {l.rstrip("\n") for l in open(toy["gff3"]) if not l.startswith("#")}
    out = tmp_path / "m"
    run(capsys, "subset", toy["gfa"], toy["gff3"], "--ref-sample", "REF", "--feature", "TOY_gA", "--flank", "5",
        "--outdir", out, "--quiet")
    copied = [l.rstrip("\n") for l in open(out / "TOY_gA" / "mini.gff3") if not l.startswith("#")]
    assert copied and set(copied) <= original  # byte-for-byte, including attribute text and order
    # a value with an encoded comma and semicolon must survive
    g = tmp_path / "enc.gff3"
    g.write_text("##gff-version 3\nchr1\tx\tgene\t31\t118\t.\t+\t.\tID=TOY_gA;Note=a%2Cb%3Bc\n")
    run(capsys, "subset", toy["gfa"], g, "--ref-sample", "REF", "--feature", "TOY_gA", "--flank", "5", "--outdir", out / "e", "--quiet")
    assert "Note=a%2Cb%3Bc" in open(out / "e" / "TOY_gA" / "mini.gff3").read()
