"""Toolkit-independent display logic shared by the GUI (and testable headless):
reading-frame lane assignment for features, as in Artemis's FeatureDisplay."""

from __future__ import annotations

from .feature import Feature
from .location import Segment

# Lane names, top to bottom, of the classic Artemis display.
LANES = ("+3", "+2", "+1", "fwd", "scale", "rev", "-1", "-2", "-3")
CODING_KEYS = {"CDS", "cds?", "BLASTCDS"}


def segment_lanes(feature: Feature, seq_len: int, show_frames: bool = True) -> list[tuple[Segment, str]]:
    """Return ``(segment, lane)`` for each segment of ``feature``.

    Coding features go in the lane of the reading frame they are translated in
    (each exon separately, honouring ``/codon_start``); everything else sits on
    the forward or reverse DNA line.
    """
    out = []
    coding = show_frames and feature.key in CODING_KEYS
    done = 0
    offset = feature.codon_start - 1
    for seg in feature.location.segments:
        if not coding:
            out.append((seg, "fwd" if seg.strand >= 0 else "rev"))
            continue
        phase = offset if done == 0 else (3 - (done - offset) % 3) % 3
        if seg.strand >= 0:
            frame = (seg.start - 1 + phase) % 3
            out.append((seg, f"+{frame + 1}"))
        else:
            frame = (seq_len - seg.end + phase) % 3
            out.append((seg, f"-{frame + 1}"))
        done += seg.length
    return out
