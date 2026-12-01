import pytest

from panannograph.coords import WalkCoords
from panannograph.dna import revcomp
from panannograph.gfa import GFAError, Walk, read_segment_sequences, scan_graph


@pytest.fixture(scope="module")
def graph(toy):
    g = scan_graph(toy["gfa"], keep=lambda *a: True)
    seqs = read_segment_sequences(toy["gfa"], {sid for w in g.kept for sid, _ in w.steps()})
    return g, seqs


def spelled(walk, seqs):
    return "".join(seqs[s] if o == "+" else revcomp(seqs[s]) for s, o in walk.steps())


def test_reference_coordinates(graph, gen):
    g, seqs = graph
    ref = next(w for w in g.kept if w.sample == "REF")
    c = WalkCoords(ref, g.seg_len)
    assert (c.start, c.end, len(c)) == (0, 223, 30)
    hits = c.overlapping(30, 65)
    assert sum(h.length for h in hits) == 35
    assert c.sequence(30, 65, seqs) == gen.REF[30:65]
    assert hits[0].label() == "1+[30:35]"  # a partial first segment shows its slice


def test_every_window_on_every_walk_spells_correctly(graph):
    """Includes ALT3, stored reverse-complemented, where steps are '<'."""
    g, seqs = graph
    for w in g.kept:
        c = WalkCoords(w, g.seg_len)
        text = spelled(w, seqs)
        assert len(text) == c.end - c.start
        for a, b in [(0, 1), (0, 223), (5, 17), (17, 18), (99, 150), (222, 223), (60, 61), (88, 92)]:
            b = min(b, len(text))
            assert c.sequence(a, b, seqs) == text[a:b], (w.name, a, b)


def test_reversed_walk_hits_use_forward_segment_coordinates(graph):
    g, seqs = graph
    alt3 = next(w for w in g.kept if w.sample == "ALT3")
    c = WalkCoords(alt3, g.seg_len)
    assert all(o == "-" for o in c.orients)
    for h in c.overlapping(0, 223):
        piece = seqs[h.seg_id][h.seg_ov_start : h.seg_ov_end]
        assert 0 <= h.seg_ov_start < h.seg_ov_end <= h.seg_len
        assert len(piece) == h.length


def test_regions_outside_the_walk(graph):
    g, _ = graph
    ref = next(w for w in g.kept if w.sample == "REF")
    c = WalkCoords(ref, g.seg_len)
    assert c.overlapping(500, 600) == [] and c.overlapping(10, 10) == []
    assert sum(h.length for h in c.overlapping(-50, 20)) == 20  # clipped
    assert sum(h.length for h in c.overlapping(200, 999)) == 23


def test_nonzero_walk_start_is_respected(graph):
    g, seqs = graph
    ref = next(w for w in g.kept if w.sample == "REF")
    shifted = Walk(ref.sample, ref.hap, ref.seqid, 1000, 1223, ref.raw, "W")
    c = WalkCoords(shifted, g.seg_len)
    assert (c.start, c.end) == (1000, 1223)
    assert c.sequence(1030, 1065, seqs) == spelled(ref, seqs)[30:65]
    assert c.overlapping(0, 100) == []


def test_unknown_length_raises(graph):
    g, _ = graph
    with pytest.raises(GFAError, match="no known length"):
        WalkCoords(Walk("A", "0", "c", 0, None, ">999999", "W"), g.seg_len)
