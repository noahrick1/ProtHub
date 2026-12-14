"""Sequences of the protein domains routinely fused into a chain to make it
crystallise -- T4 lysozyme, apocytochrome b562RIL (BRIL), and the rest of the
GPCR-crystallography "fusion partner toolchest" (Chun et al. 2012).

A deposited entry often carries one of these spliced into a loop or a terminus
with no sequence-database annotation naming it: no ``SEQADV``, a single
self-referencing ``DBREF``, one UniProt accession in SIFTS. The only signal is
that the residues do not align to the target's own reference sequence.

:func:`identify` puts a name to such an unaligned run when it matches one of
these -- purely for the label. :mod:`prothub.core.construct` decides what to do
with an unaligned run whether or not it gets a name.
"""
from __future__ import annotations

import difflib
from typing import Dict, Optional, Tuple

# name -> one representative sequence. The engineered point mutants actually
# used in structures (T4 lysozyme C54T/C97A, the b562 -> b562RIL substitutions)
# sit well within the match threshold of their parent, so one entry per family
# is enough to recognise them.
PARTNERS: Dict[str, str] = {
    "T4 lysozyme": (
        "MNIFEMLRIDERLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNCNGVITKDEAEKLFNQDVDAAVRG"
        "ILRNAKLKPVYDSLDAVRRCALINMVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSIWYNQTPNRAKRVITTFR"
        "TGTWDAYKNL"
    ),
    "apocytochrome b562RIL (BRIL)": (
        "ADLEDNWETLNDNLKVIEKADNAAQVKDALTKMRAAALDAQKATPPKLEDKSPDSPEMKDFRHGFDILVGQIDDALK"
        "LANEGKVKEAQAAAEQLKTTRNAYIQKYLE"
    ),
    "rubredoxin": "MAKWVCKICGYIYDEDAGDPDNGISPGTKFEELPDDWVCPICGAPKSEFEKLED",
    "Pyrococcus glycogen synthase (PGS)": (
        "MKVLLLGFEFLPVKVGGLAEALTAISEALASLGHEVLVFTPSHGRFQGEEIGKIRVFGEEVQVKVSYEERGNLRIYRI"
        "GGGLLDSEDVYGPGWDGLIRKAVTFGRASVLLLNDLLREEEPLPDVVHFHDWHTVFAGALIKKYFKIPAVFTIHRLNK"
        "SKLPAFYFHEAGLSELAPYPDIDPEHTGGYIADIVTTVSRGYLIDEWGFFRNFEGKITYVFNGIDCSFWNESYLTGSR"
        "DERKKSLLLSKFGMDEGVTFMFIGRFDRGQKGVDVLLKAIEILSSKKEFQEMRFIIIGKGDPELEGWARSLEEKHGNV"
        "KVITEMLSREFVRELYGSVDFVIIPSYFEPFGLVALEAMCLGAIPIASAVGGLRDIITNETGILVKAGDPGELANAIL"
        "KALELSRSDLSKFRENCKKRAMSFSWEKSAERYVKAYTGSIDRAFDFIL"
    ),
    "flavodoxin": (
        "MAITGIFFGSDTGNTENIAKMIQKQLGKDVADVHDIAKSSKEDLEAYDILLLGIPTWYYGEAQCDWDDFFPTLEEIDF"
        "NGKLVALFGCGDQEDYAEYFCDALGTIRDIIEPRGATIVGHWPTAGYHFEASKGLADDDHFVGLAIDEDRQPELTAER"
        "VEKWVKQISEELHLDEILNA"
    ),
}

# Shortest exact common substring taken as a positive identification. A run of
# this many consecutive residues shared verbatim between two unrelated proteins
# does not occur by chance; using an exact match rather than a percent identity
# tolerates the frame shift where a run is modelled with unresolved loops in
# the middle (its residues arrive here concatenated, with the gaps closed up).
_MIN_EXACT_RUN = 18
_MIN_LEN = 30            # don't try to name anything shorter than this


def identify(seq: str) -> Optional[Tuple[str, int]]:
    """``(partner_name, longest_exact_match_length)`` for the fusion partner
    ``seq`` shares the longest verbatim stretch with, if that stretch is at
    least :data:`_MIN_EXACT_RUN` residues; otherwise ``None``. ``seq`` is
    one-letter, standard residues."""
    seq = (seq or "").upper()
    if len(seq) < _MIN_LEN:
        return None
    best: Optional[Tuple[str, int]] = None
    for name, ref in PARTNERS.items():
        m = difflib.SequenceMatcher(None, seq, ref, autojunk=False).find_longest_match(
            0, len(seq), 0, len(ref))
        if m.size >= _MIN_EXACT_RUN and (best is None or m.size > best[1]):
            best = (name, m.size)
    return best
