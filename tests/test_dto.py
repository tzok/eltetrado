import rnapolis.annotator
import rnapolis.parser

from eltetrado.analysis import eltetrado
from eltetrado.cli import handle_input_file, read_secondary_structure_from_dssr
from eltetrado.dto import convert_nucleotides, convert_tetrads, generate_dto


def test_generate_dto_with_incomplete_nucleotide_in_loop():
    cif = handle_input_file("tests/files/8u5j-assembly1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, 1, nucleic_acid_only=False)
    analysis = eltetrado(
        rnapolis.annotator.extract_base_interactions(structure3d), structure3d, False
    )
    dto = generate_dto(analysis)
    assert len(dto.quadruplexDotBracket.loop) == len(
        dto.quadruplexDotBracket.sequence
    )


def test_convert_nucleotides():
    """
    Load structure in nucleic_acid_only=False mode, but still do not serialize non-nucleotides in convert_nucleotides()
    """
    cif = handle_input_file("tests/files/6fc9-assembly-1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, nucleic_acid_only=False)
    base_interactions = rnapolis.annotator.extract_base_interactions(structure3d)
    analysis = eltetrado(base_interactions, structure3d, False)
    nucleotides = convert_nucleotides(analysis)
    assert len(nucleotides) == 27
    assert all(hasattr(nt, "sugarPucker") for nt in nucleotides)
    assert any(nt.sugarPucker == "South" for nt in nucleotides)


def test_ions():
    """
    Load structure in nucleic_acid_only=False mode and get the ions analysis
    """
    cif = handle_input_file("tests/files/7dju-assembly-1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, nucleic_acid_only=False)
    base_interactions = rnapolis.annotator.extract_base_interactions(structure3d)
    analysis = eltetrado(base_interactions, structure3d, False)
    tetrads = convert_tetrads(analysis.helices[0].quadruplexes[0])
    assert len(tetrads) > 0
    assert len(tetrads[0].ionsChannel) > 0
    assert tetrads[0].ionsChannel[0] == "Pt"


def test_7zko():
    """
    In 7zko there are two helices, but the second one has only one tetrad
    so it is discarded as spurious and only one helix is reported
    """
    cif = handle_input_file("tests/files/7zko-assembly-1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, 1)
    structure2d = read_secondary_structure_from_dssr(
        structure3d, 1, "tests/files/7zko-assembly-1.json"
    )
    analysis = eltetrado(structure2d, structure3d, False)
    assert len(analysis.helices) == 1
    dto = generate_dto(analysis)
    assert len(dto.helices) == 1

    raw = eltetrado(structure2d, structure3d, False, True)
    assert len(raw.helices) == 2
    assert len(raw.helices[1].quadruplexes) == 1
    assert len(raw.helices[1].quadruplexes[0].tetrads) == 1


def test_1v3p():
    """
    In 1v3p there is one helix with two quadruplexes, but each has only
    one tetrad so the whole helix is discarded as spurious
    """
    cif = handle_input_file("tests/files/1v3p-assembly-1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, 1)
    structure2d = read_secondary_structure_from_dssr(
        structure3d, 1, "tests/files/1v3p-assembly-1.json"
    )
    analysis = eltetrado(structure2d, structure3d, False)
    assert len(analysis.helices) == 0

    dto = generate_dto(analysis)
    assert len(dto.helices) == 0

    raw = eltetrado(structure2d, structure3d, False, True)
    assert len(raw.helices) == 1
    assert len(raw.helices[0].quadruplexes) == 2
    assert len(raw.helices[0].quadruplexes[0].tetrads) == 1
    assert len(raw.helices[0].quadruplexes[1].tetrads) == 1


def test_2awe():
    """
    In 2awe there is a residue G.U4 which only has the phosphorus group
    and is therefore not recognized as a nucleotide, but it was present in the
    loop section of the output JSON
    """
    cif = handle_input_file("tests/files/2awe-assembly-1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, 1)
    structure2d = read_secondary_structure_from_dssr(
        structure3d, 1, "tests/files/2awe-assembly-1.json"
    )
    analysis = eltetrado(structure2d, structure3d, False)
    dto = generate_dto(analysis)
    assert "G.U4" not in [nt.fullName for nt in dto.nucleotides]
    assert "G.U4" not in [
        nt
        for h in dto.helices
        for q in h.quadruplexes
        for loop in q.loops
        for nt in loop.nucleotides
    ]


def test_5v3f():
    """
    In 5V3F there are O+ and O- tetrads and the two-line dot-bracket has to take that into account.

    The sugar line in ``quadruplexDotBracket`` follows the same sequence layout
    and uses ``N``/``S``/``?`` for sugar pucker, with ``-`` preserved at chain
    breaks.
    """
    cif = handle_input_file("tests/files/5v3f-assembly-1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, 1)
    structure2d = read_secondary_structure_from_dssr(
        structure3d, 1, "tests/files/5v3f-assembly-1.json"
    )
    analysis = eltetrado(structure2d, structure3d, False)
    dto = generate_dto(analysis)
    assert (
        dto.dotBracket.sequence == "GUGCGAAGGGACGGUGCGGAGAGGAGAGCAC-GGGACGGUGCGGAGAGGAG"
    )
    assert dto.dotBracket.line1 == ".......([{..)].(.[{.).]}.}.....-([{..)].(.[{.).]}.}"
    assert dto.dotBracket.line2 == ".......([(..[{.).]}.{.)].}.....-([(..[{.).]}.{.)].}"
    assert len(dto.quadruplexDotBracket.sugar) == len(dto.quadruplexDotBracket.sequence)
    assert set(dto.quadruplexDotBracket.sugar) <= {"N", "S", "?", "-"}


def test_6a85():
    """
    In 6A85 the two-line dot-bracket notation requires more than 10 different bracket levels
    """
    cif = handle_input_file("tests/files/6a85-assembly1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, 1)
    structure2d = read_secondary_structure_from_dssr(
        structure3d, 1, "tests/files/6a85-assembly1.json"
    )
    analysis = eltetrado(structure2d, structure3d, False)
    dto = generate_dto(analysis)
    assert (
        dto.dotBracket.sequence
        == "AGAGAGATGGGTGCGTT-AGAGAGATGGGTGCGTT-AGAGAGATGGGTGCGTT-AGAGAGATGGGTGCGTT"
    )
    assert (
        dto.dotBracket.line1
        == ".([[{{.<ABCDE.F..-.)(][}.>abcde.f..-.{)(]<.ABCDEF.G..-.}])}>.abcdef.g.."
    )
    assert (
        dto.dotBracket.line2
        == ".(([[{.<ABCDE.F..-.{)(][.<ABCDE.F..-.}{)G].>abcde.f..-.)}]g}.>abcde.f.."
    )


def test_6fc9_path_is_serialized():
    cif = handle_input_file("tests/files/6fc9-assembly-1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, nucleic_acid_only=False)
    base_interactions = rnapolis.annotator.extract_base_interactions(structure3d)
    analysis = eltetrado(base_interactions, structure3d, False)
    dto = generate_dto(analysis)

    assert dto.helices[0].quadruplexes[0].handedness == "right"
    assert dto.helices[0].quadruplexes[0].tetradPolarities == [
        "clockwise",
        "anticlockwise",
    ]
    assert dto.helices[0].quadruplexes[0].path == [
        "A1",
        "B1",
        "B4",
        "A4",
        "A3",
        "B3",
        "B2",
        "A2",
    ]


def test_2ms9_handedness_and_polarity_are_serialized():
    cif = handle_input_file("tests/files/2ms9.cif")
    structure3d = rnapolis.parser.read_3d_structure(cif, nucleic_acid_only=False)
    base_interactions = rnapolis.annotator.extract_base_interactions(structure3d)
    analysis = eltetrado(base_interactions, structure3d, False)
    dto = generate_dto(analysis)

    quadruplex = dto.helices[0].quadruplexes[0]

    assert quadruplex.handedness == "left"
    assert quadruplex.tetradPolarities == [
        "clockwise",
        "clockwise",
        "anticlockwise",
        "anticlockwise",
    ]
    assert quadruplex.tags == [
        "has_bulge",
        "has_snapback",
        "has_inverted_strand_polarity",
        "v_loop",
        "two_block",
    ]


def test_serialized_path_tetrad_letters_follow_5p_order_in_5v3f():
    cif = handle_input_file("tests/files/5v3f-assembly-1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, 1)
    structure2d = read_secondary_structure_from_dssr(
        structure3d, 1, "tests/files/5v3f-assembly-1.json"
    )
    analysis = eltetrado(structure2d, structure3d, False)
    dto = generate_dto(analysis)

    assert dto.helices[0].quadruplexes[0].path == [
        "A1",
        "B1",
        "C1",
        "A2",
        "B2",
        "C2",
        "A3",
        "B3",
        "C3",
        "A4",
        "B4",
        "C4",
    ]


def test_strand_polarities_serialized():
    cif = handle_input_file("tests/files/6fc9-assembly-1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, nucleic_acid_only=False)
    base_interactions = rnapolis.annotator.extract_base_interactions(structure3d)
    analysis = eltetrado(base_interactions, structure3d, False)
    dto = generate_dto(analysis)

    quadruplex = dto.helices[0].quadruplexes[0]
    assert len(quadruplex.strandPolarities) == 4
    for tract_polarities in quadruplex.strandPolarities:
        for p in tract_polarities:
            assert p in ("plus", "minus", None)


def test_5de5_strand_polarities_serialized():
    cif = handle_input_file("tests/files/5de5-assembly1.cif.gz")
    structure3d = rnapolis.parser.read_3d_structure(cif, 1, nucleic_acid_only=False)
    base_interactions = rnapolis.annotator.extract_base_interactions(structure3d)
    analysis = eltetrado(base_interactions, structure3d, False)
    dto = generate_dto(analysis)

    quadruplex = dto.helices[0].quadruplexes[0]
    assert len(quadruplex.strandPolarities) == 4

    # Find the tract containing G20 and assert it has mixed polarities
    for tract, tract_polarities in zip(
        quadruplex.tracts, quadruplex.strandPolarities, strict=True
    ):
        if "A.G20" in tract:
            values = [p for p in tract_polarities if p is not None]
            assert "plus" in values and "minus" in values
            assert tract_polarities[tract.index("A.G20")] == "minus"
