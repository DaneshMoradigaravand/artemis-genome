import pytest

from artemis_genome import Location, LocationError


@pytest.mark.parametrize("text", [
    "467", "340..565", "<345..500", "<1..>888", "102.110", "123^124",
    "complement(34..126)", "join(12..78,134..202)", "order(1..5,8..10)",
    "complement(join(2691..4571,4918..5163))", "join(complement(1..10),20..30)",
    "J00194.1:100..202", "complement(<1..>500)",
])
def test_round_trip(text):
    assert Location.parse(text).to_string() == text


def test_complement_join_order_is_biological():
    loc = Location.parse("complement(join(10..20,30..40))")
    assert [(s.start, s.end, s.strand) for s in loc.segments] == [(30, 40, -1), (10, 20, -1)]
    assert loc.strand == -1 and loc.start == 10 and loc.end == 40 and loc.length == 22


def test_join_of_complements_normalises():
    loc = Location.parse("join(complement(30..40),complement(10..20))")
    assert loc.to_string() == "complement(join(10..20,30..40))"


def test_partials():
    loc = Location.parse("complement(<5..>50)")
    assert loc.partial_5prime and loc.partial_3prime


def test_whitespace_and_errors():
    assert Location.parse("join(1..2,\n 5..6)").to_string() == "join(1..2,5..6)"
    with pytest.raises(LocationError):
        Location.parse("join(1..2")
    with pytest.raises(LocationError):
        Location.parse("abc")


def test_complemented_and_shift():
    loc = Location.parse("join(1..3,7..9)")
    assert loc.complemented().to_string() == "complement(join(1..3,7..9))"
    assert loc.shifted(10).to_string() == "join(11..13,17..19)"
