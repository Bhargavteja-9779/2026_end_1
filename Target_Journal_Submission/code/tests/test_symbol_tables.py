"""The DOCX converter's symbol tables, checked against Unicode itself.

These tables are lookup dictionaries whose wrong entries are invisible: a wrong glyph
still renders, still looks like mathematics, and passes every structural check. Four of
them shipped in a document already called ready. The per-cohort sampling variance $s_g$
printed as $s_\\gamma$ because "g" was mapped to U+1D67 GREEK SUBSCRIPT SMALL LETTER
GAMMA; "d" was mapped to U+1D48, a *super*script; and "A" and "B" were mapped to
themselves, so they rendered full size as though they were not subscripts.

Nothing caught that, because every tool in the chain was asking whether the output was
well-formed rather than whether it meant the right thing. These tests ask the second
question, by reading each mapping's Unicode character name.
"""
from __future__ import annotations

import pathlib
import re
import unicodedata

import pytest

JS = (pathlib.Path(__file__).resolve().parents[1] / "scripts" / "build_docx.js")

DIGIT = {"0": "ZERO", "1": "ONE", "2": "TWO", "3": "THREE", "4": "FOUR",
         "5": "FIVE", "6": "SIX", "7": "SEVEN", "8": "EIGHT", "9": "NINE"}
PUNCT = {"+": "PLUS", "-": "MINUS", "(": "PARENTHESIS", ")": "PARENTHESIS",
         "=": "EQUALS"}


def _table(name: str) -> dict[str, str]:
    """Pull one `const NAME = { ... };` object literal out of the converter."""
    src = JS.read_text(encoding="utf-8")
    m = re.search(rf"const {name}\s*=\s*\{{(.*?)\}};", src, re.S)
    assert m, f"{name} table not found in {JS.name}"
    out = {}
    for k, v in re.findall(r'"((?:[^"\\]|\\.)*)"\s*:\s*"((?:[^"\\]|\\.)*)"', m.group(1)):
        out[k.encode().decode("unicode_escape")] = v.encode().decode("unicode_escape")
    assert out, f"{name} parsed empty"
    return out


def _expected_token(key: str) -> str:
    if key in DIGIT:
        return DIGIT[key]
    if key in PUNCT:
        return PUNCT[key]
    assert key.isalpha() and len(key) == 1, f"unhandled key {key!r}"
    return f"LETTER {key.upper()}"


@pytest.mark.parametrize("table,kind", [("SUP", "SUPERSCRIPT"), ("SUB", "SUBSCRIPT")])
def test_script_tables_map_to_the_right_unicode_character(table, kind):
    """Every entry must be a real script character for exactly that key.

    Catches, in order of how badly each one misleads: a Greek glyph standing in for a
    Latin letter, a superscript sitting in the subscript table, and an identity mapping
    that silently renders full size.
    """
    other = "SUBSCRIPT" if kind == "SUPERSCRIPT" else "SUPERSCRIPT"
    for key, val in _table(table).items():
        assert len(val) == 1, f"{table}[{key!r}] is not a single character: {val!r}"
        name = unicodedata.name(val, "")
        assert name, f"{table}[{key!r}] -> U+{ord(val):04X} has no Unicode name"
        assert kind in name, (
            f"{table}[{key!r}] -> U+{ord(val):04X} {name!r} is not a {kind}. "
            f"An identity or look-alike mapping renders plausibly and corrupts the "
            f"notation silently.")
        assert other not in name, (
            f"{table}[{key!r}] -> {name!r} is a {other} in the {kind} table")
        tok = _expected_token(key)
        assert tok in name, (
            f"{table}[{key!r}] -> U+{ord(val):04X} {name!r} does not contain {tok!r}: "
            f"it renders as a different symbol than the source asked for")
        if key.isascii() and key.isalpha():
            assert "GREEK" not in name, (
                f"{table}[{key!r}] -> {name!r}: a Latin key mapped to a Greek glyph")


def test_greek_symbol_names_match_their_latex_command():
    """`\\tau` must produce a tau, and the case must match: `\\Phi` is not `\\phi`."""
    greek = ("alpha beta gamma delta epsilon theta lambda mu nu pi rho sigma tau phi "
             "Phi Sigma Omega Lambda Gamma Theta").split()
    sym = _table("SYM")
    for g in greek:
        key = "\\" + g
        if key not in sym:
            continue
        name = unicodedata.name(sym[key], "")
        assert "GREEK" in name, f"SYM[{key!r}] -> {name!r} is not a Greek letter"
        # Unicode spells it LAMDA, not LAMBDA. A real quirk of the standard, not a
        # mapping error - this test found it on its first run.
        want = {"lambda": "LAMDA", "Lambda": "LAMDA"}.get(g, g).upper()
        assert want in name, f"SYM[{key!r}] -> {name!r} is not {g}"
        case = "CAPITAL" if g[0].isupper() else "SMALL"
        assert case in name, f"SYM[{key!r}] -> {name!r} has the wrong case"


def test_no_symbol_maps_to_a_plain_ascii_letter_or_digit():
    """An identity mapping means the glyph was never translated at all."""
    for table in ("SUP", "SUB"):
        for key, val in _table(table).items():
            assert not (val.isascii() and val.isalnum()), (
                f"{table}[{key!r}] maps to plain ASCII {val!r}, so it renders as "
                f"ordinary text rather than a script")
