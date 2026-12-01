import pytest

from panannograph.gfa import GFAError, SegmentLengths, Walk, parse_p, parse_w, read_segment_sequences, scan_graph


def test_scan_toy_counts(toy):
    g = scan_graph(toy["gfa"])
    assert (g.n_segments, g.n_links, g.n_walks, g.n_paths) == (43, 57, 6, 0)
    assert g.headers == ["H\tVN:Z:1.1\tRS:Z:REF"] and g.n_no_sequence == 0
    ref = next(w for w in g.walks if w.sample == "REF")
    assert (ref.bp, ref.declared_bp, ref.n_steps, ref.missing) == (223, 223, 30, 0)
    assert all(w.bp == w.declared_bp for w in g.walks)


def test_keep_predicate_returns_full_walk(toy):
    g = scan_graph(toy["gfa"], keep=lambda s, h, q: s == "REF")
    assert [w.name for w in g.kept] == ["REF#0#chr1"]
    assert len(list(g.kept[0].steps())) == 30


def test_walk_steps_and_orientation():
    w = Walk("S", "1", "c", 0, 10, ">12<7>x_3", "W")
    assert list(w.steps()) == [("12", "+"), ("7", "-"), ("x_3", "+")] and w.n_steps() == 3


def test_w_line_with_star_coordinates():
    w = parse_w("W\tA\t0\tc1\t*\t*\t>1>2".split("\t"))
    assert (w.start, w.end) == (None, None)


def test_short_w_line_is_an_error(tmp_path):
    p = tmp_path / "bad.gfa"
    p.write_text("S\t1\tAC\nW\tA\t0\tc1\t0\t2\n")
    with pytest.raises(GFAError, match="line 2"):
        scan_graph(str(p))


def test_p_lines_match_w_lines(toy, tmp_path):
    lines = []
    for line in open(toy["gfa"]):
        f = line.rstrip("\n").split("\t")
        if f[0] == "W":
            import re
            steps = ",".join(f"{sid}{'+' if o == '>' else '-'}" for o, sid in re.findall(r"([<>])(\d+)", f[6]))
            lines.append(f"P\t{f[1]}#{f[2]}#{f[3]}\t{steps}\t*\n")
        else:
            lines.append(line)
    p = tmp_path / "paths.gfa"
    p.write_text("".join(lines))
    w_scan, p_scan = scan_graph(toy["gfa"]), scan_graph(str(p))
    assert p_scan.n_paths == 6 and p_scan.n_walks == 0
    key = lambda w: (w.sample, w.hap, w.seqid, w.n_steps, w.bp)
    assert sorted(map(key, w_scan.walks)) == sorted(map(key, p_scan.walks))
    assert all(w.end == w.bp for w in p_scan.walks)  # P lines have no end: it is filled in from the lengths


def test_p_line_name_forms():
    assert parse_p(["P", "IRGSP#0#Chr1", "1+", "*"]).seqid == "Chr1"
    assert parse_p(["P", "IRGSP#Chr1", "1+", "*"]).hap == "0"
    assert parse_p(["P", "chr1", "1+", "*"]).sample == "chr1"
    assert parse_p(["P", "a#0#ctg#1", "1+", "*"]).seqid == "ctg#1"


def test_non_numeric_and_sparse_ids_use_dict(tmp_path):
    p = tmp_path / "x.gfa"
    p.write_text("S\ts1\tACGT\nS\ts2\tGG\nS\t5000000000\tT\nW\tA\t0\tc\t0\t7\t>s1>s2>5000000000\n")
    g = scan_graph(str(p))
    assert g.walks[0].bp == 7 and g.walks[0].missing == 0
    s = SegmentLengths()
    s.add("1", 5)
    s.add("2000000000", 9)  # jumps past the dense limit: must still answer for the earlier id
    assert (s.get("1"), s.get("2000000000"), s.get("3")) == (5, 9, 0)


def test_star_sequence_uses_ln_tag(tmp_path):
    p = tmp_path / "x.gfa"
    p.write_text("S\t1\t*\tLN:i:30\nS\t2\t*\nW\tA\t0\tc\t0\t30\t>1>2\n")
    g = scan_graph(str(p))
    assert g.n_no_sequence == 1 and g.walks[0].bp == 30 and g.walks[0].missing == 1


def test_walk_before_segments_is_flagged(tmp_path):
    p = tmp_path / "x.gfa"
    p.write_text("W\tA\t0\tc\t0\t4\t>1\nS\t1\tACGT\n")
    g = scan_graph(str(p))
    assert g.walks[0].missing == 1


def test_read_segment_sequences(toy):
    seqs = read_segment_sequences(toy["gfa"], {"1", "2", "nope"})
    assert set(seqs) == {"1", "2"} and len(seqs["1"]) == 35  # backbone up to the first variant (V10 at 35)
    assert read_segment_sequences(toy["gfa"], set()) == {}
