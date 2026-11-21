"""alternative_starts — because `start_lost` names the damage, not the outcome.

Measured on 7 real designs that destroy a start methionine in a shipped 24,000-oligo pool, the
outcome is three different things: an ATG at residue 2 (one residue shorter, probably near-native),
no usable start until residue 32 with in-frame ATGs 12 and 15 codons upstream (truncated OR
extended, genuinely ambiguous), and no in-frame ATG anywhere in the CDS with an in-frame stop just
upstream (a true null). One label covering all three is wrong in both directions.
"""

from __future__ import annotations

from magestic.genomics.consequence import (
    AlternativeStarts,
    alternative_starts,
    build_gene_index,
)

# TAA GGG | ATG AAA ATG GGG TAA | padding      CDS = 6..27
SEQ = "TAAGGG" + "ATG" + "AAAATGGGG" + "TAA" + "G" * 20
MODEL = {"G1": ("chrT", "+", [(6, 27)])}
GENOME = {"chrT": SEQ}


def _call(**kw):
    return alternative_starts(GENOME, MODEL, "G1", "chrT", 6, "A", "G", **kw)


def test_it_never_makes_a_call():
    assert _call().verdict == "inspect"


def test_the_reference_start_is_reported_so_the_annotation_can_be_doubted():
    r = _call()
    assert r.reference_start_codon == "ATG"
    assert r.edited_start_codon == "GTG"


def test_a_downstream_in_frame_atg_is_found_with_the_cost_of_using_it():
    r = _call()
    assert r.downstream[0] == (3, 2, False)          # residue 3, loses 2, not blocked
    assert r.nearest_usable_downstream == (3, 2)


def test_an_in_frame_stop_before_a_downstream_atg_marks_it_unusable():
    """An ATG the ribosome cannot reach is not an alternative start."""
    seq = "TAAGGG" + "ATG" + "TAAATGGGG" + "TAA" + "G" * 20
    r = alternative_starts({"chrT": seq}, MODEL, "G1", "chrT", 6, "A", "G")
    assert r.downstream[0][2] is True
    assert r.nearest_usable_downstream is None


def test_no_downstream_atg_at_all_is_reported_as_such():
    seq = "TAAGGG" + "ATG" + "AAAGGGGGG" + "TAA" + "G" * 20
    r = alternative_starts({"chrT": seq}, MODEL, "G1", "chrT", 6, "A", "G")
    assert r.downstream == () and r.nearest_usable_downstream is None


def test_an_upstream_in_frame_stop_bounds_the_search():
    """Nothing beyond an in-frame stop can reach codon 1, so the scan stops there."""
    r = _call()
    assert r.upstream_stop_at == 2
    assert r.upstream == ()


def test_an_upstream_atg_with_no_intervening_stop_is_a_candidate():
    seq = "AAAATG" + "ATG" + "AAAGGGGGG" + "TAA" + "G" * 20
    r = alternative_starts({"chrT": seq}, MODEL, "G1", "chrT", 6, "A", "G")
    assert r.upstream and r.upstream[0][0] == 1       # one codon upstream
    assert r.upstream_stop_at is None


def test_an_upstream_atg_inside_ANOTHER_gene_is_flagged_as_overlapping():
    """🔴 An N-terminal extension running into a neighbouring ORF is an artifact of looking, not a
    protein. Without the gene index the column says `unknown` rather than `none`."""
    seq = "AAAATG" + "ATG" + "AAAGGGGGG" + "TAA" + "G" * 20
    model = {"G1": ("chrT", "+", [(6, 27)]), "NEIGHBOUR": ("chrT", "+", [(0, 6)])}
    gi = build_gene_index(model)
    with_idx = alternative_starts({"chrT": seq}, model, "G1", "chrT", 6, "A", "G", gene_index=gi)
    assert with_idx.upstream[0][1] == "NEIGHBOUR"
    without = alternative_starts({"chrT": seq}, model, "G1", "chrT", 6, "A", "G")
    assert without.upstream[0][1] == "unknown"


def test_it_works_on_the_minus_strand():
    from magestic.genomics.consequence import build_cds, translate
    rc = str.maketrans("ACGT", "TGCA")
    plus = SEQ.translate(rc)[::-1]
    n = len(SEQ)
    model = {"G1": ("chrT", "-", [(n - 27, n - 6)])}
    assert translate(build_cds(plus, model["G1"][2], "-"))[0] == "M"
    r = alternative_starts({"chrT": plus}, model, "G1", "chrT", n - 7, "T", "C")
    assert r.reference_start_codon == "ATG"
    assert r.downstream[0] == (3, 2, False)
