#!/usr/bin/env python3
"""Check structural requirements for the PLOS ONE manuscript source and PDF."""

import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SOURCE = REPO / "report" / "plos-one" / "final-plos-one.tex"
PDF = SOURCE.with_suffix(".pdf")


def extract_pdf_text(path):
    """Extract the text of one figure PDF for the internal-label scan.

    Primary: `pdftotext` (poppler), verified present on this VM.
    Fallback: pypdf, if installed. If neither is available, exit
    loudly with a clear message instead of silently skipping the scan.
    """
    pdftotext = shutil.which("pdftotext")
    if pdftotext is not None:
        result = subprocess.run([pdftotext, str(path), "-"],
                                capture_output=True, text=True)
        assert result.returncode == 0, \
            f"pdftotext failed on {path}: {result.stderr.strip()}"
        return result.stdout
    try:
        from pypdf import PdfReader
    except ImportError:
        sys.exit("ERROR: figure-art scan needs pdftotext or pypdf; "
                 "neither is available, refusing to skip the scan")
    return "\n".join(page.extract_text() or ""
                     for page in PdfReader(str(path)).pages)


def main():
    text = SOURCE.read_text()
    abstract = text.split(r"\section*{Abstract}", 1)[1].split(r"\section*{Introduction}", 1)[0]
    plain = re.sub(r"\\[a-zA-Z]+|[{}]", " ", abstract)
    words = re.findall(r"\b[\w'-]+\b", plain)
    # 2026-11-23: Reza dropped the 300-word abstract cap ("I don't care how
    # long the abstract gets"). The count is still printed, not enforced.
    # 2026-11-09: Reza ordered p-values and Bayesian results INTO the abstract; the no-statistics rule is retired.
    assert "—" not in text and "–" not in text
    # 2026-11-29: Reza's rule, no em dash (U+2014) or en dash (U+2013) in
    # the plots or the entire text. The tex is checked above; the figure
    # build scripts are checked here because their strings render into
    # the figures. Other scripts may contain dashes in comments or
    # strings that never render; only these eight are scanned.
    figure_scripts = [
        "build_fig1_fractions.py", "build_fig2_concentration.py",
        "build_fig3_hierarchy.py", "build_fig4_drift.py",
        "build_fig5_interneuron.py", "figstyle.py",
        "build_si_figures.py", "build_all_figures.sh",
    ]
    for name in figure_scripts:
        content = (REPO / "scripts" / name).read_text()
        assert "—" not in content and "–" not in content, \
            f"Forbidden dash in figure script {name}"
    # Nine main figures (transport Figure D1 is listed as a file in Appendix D, 2026-11-28). Supporting figures (S1 Fig, S2 Fig, ...) are
    # allowed only in the Supporting Information section, where they are
    # listed as files (figures-si/...) with captions AND embedded with
    # \includegraphics directly after their caption (2026-12-08: Reza
    # ordered all 6 embedded in the PDF; the separate SI files stay in
    # the zip for PLOS).
    # 2026-12-07: nine main figures now (four pipeline flowcharts, Figures 1 to 4,
    # plus the five results figures, now Figures 5 to 9), so Figure 10 is the
    # first number that must not appear as a stale reference (was Figure 6 at five).
    assert "Figure 10" not in text
    # 2026-12-07: Reza ordered no "P1m" as a name in the paper; the cleaned
    # mature-to-old signature is named only by its descriptive phrase, and
    # the earlier 139-gene signature is named only the same way. The guard
    # is case-sensitive with word boundaries, so the lowercase filename
    # "s1-multi-unit-support.pdf" does not trip it.
    # 2026-12-07 (Pass 1 tex sweep): the same rule covers every internal-code
    # label as a name. Guard the full token list, case-sensitive, standalone
    # tokens only: P1m/P0m/P1/P0, E1/E2, LODO, M9/M10, H2/H3, YOUNG, M2,
    # "Level 0" through "Level 3" tags, "Block" followed by a number,
    # "Part 1/2/3" and "Part A/B", and s1-s4 as standalone depth-strata
    # labels. False positives avoided: the s1-s4 pattern requires the token
    # NOT to be preceded or followed by a word character or hyphen, so the
    # lowercase filenames "s1-multi-unit-support.pdf" and
    # "s2-ectopic-count.pdf" do not trip it; "Level" matches only capital-L
    # "Level" followed by a digit 0-3, so plain "level" and "four-level"
    # pass; "11pt" in \documentclass[11pt]{article} is a font size, not a
    # label, and passes; "Blocked:" in Appendix B has no digit after
    # "Block" and passes.
    forbidden_labels = [
        (r"\bP1m\b|\bP0m\b|\bP1\b|\bP0\b", "P1m/P0m/P1/P0"),
        (r"\bE1\b|\bE2\b", "E1/E2"),
        (r"\bLODO\b", "LODO"),
        (r"\bM9\b|\bM10\b", "M9/M10"),
        (r"\bH2\b|\bH3\b", "H2/H3"),
        (r"\bYOUNG\b", "YOUNG"),
        (r"\bM2\b", "M2"),
        (r"\bLevel [0-3]\b", "Level 0-3 tag"),
        (r"\bBlock [0-9]", "Block + number"),
        (r"\bPart [123AB]\b", "Part 1/2/3 or Part A/B"),
        (r"(?<![A-Za-z0-9-])s[1-4](?![A-Za-z0-9-])", "s1-s4 strata label"),
    ]
    for pattern, name in forbidden_labels:
        assert not re.search(pattern, text), \
            f"Internal label left in manuscript: {name}"
    main_body, si_section = text.split(r"\section*{Supporting Information}", 1)
    si_section = si_section.split(r"\section*{References}", 1)[0]
    assert not re.search(r"\bS\d+ Fig\b", main_body), "SI reference outside SI section"
    assert not re.search(r"\bS\d+\b", main_body), "SI label outside SI section"

    body, references = text.split(r"\section*{References}", 1)
    cited = {int(k[3:]) for group in re.findall(r"\\cite\{([^}]*)\}", body)
             for k in group.split(",")}
    # 2026-12-06: citations are \cite{refN} and the list is a thebibliography
    # with \bibitem[N]{refN}; the printed label is pinned to the key, so the
    # checker verifies label == key as well as cited == listed.
    items = re.findall(r"\\bibitem\[(\d+)\]\{ref(\d+)\}", references)
    assert items, "No \\bibitem entries found"
    assert all(int(label) == int(key) for label, key in items), \
        "bibitem label != key"
    listed = {int(key) for _, key in items}
    assert cited == listed, f"Citation mismatch: uncited={listed-cited}, missing={cited-listed}"
    # No literal [NN] citation groups may survive in the body (the [1] in the
    # \@biblabel definition is macro syntax, not a citation).
    assert not re.search(r"\[(\d+(?:\s*,\s*\d+)*)\]",
                         body.replace("\\renewcommand{\\@biblabel}[1]{#1.}", "")), \
        "Literal [NN] citation left in body"

    figures = re.findall(r"\\includegraphics\[[^]]*\]\{([^}]+)\}", main_body)
    # 2026-12-08: 9 \includegraphics lines covering 9 distinct figure files:
    # the five results figures plus the four pipeline flowcharts, each a
    # single page since the Dec 8 serif rebuild (the ContinuedFloat
    # two-page split was removed with it).
    assert len(figures) == 9, f"Expected 9 \\includegraphics lines, found {len(figures)}"
    assert len(set(figures)) == 9, \
        f"Expected 9 distinct figure files, found {len(set(figures))}: {sorted(set(figures))}"
    for figure in figures:
        assert (SOURCE.parent / figure).is_file(), f"Missing figure {figure}"
    # Every SI figure file listed in the SI section must exist (PDF and PNG).
    si_files = re.findall(r"\(figures-si/([A-Za-z0-9_.\-]+\.pdf)\)", si_section)
    assert si_files, "No SI figure files listed in the Supporting Information section"
    # 2026-12-08: the 6 SI figures are embedded in the SI section, one
    # \includegraphics directly after its own caption, and must be
    # exactly the 6 files listed in the captions, in S1 to S6 order.
    si_embeds = re.findall(r"\\includegraphics\[[^]]*\]\{figures-si/([^}]+)\}", si_section)
    assert len(si_embeds) == 6, f"Expected 6 embedded SI figures, found {len(si_embeds)}"
    assert si_embeds == si_files, \
        f"SI embeds do not match listed SI files in order: embeds={si_embeds}, listed={si_files}"
    for name in si_files:
        pdf = SOURCE.parent / "figures-si" / name
        assert pdf.is_file(), f"Missing SI figure {pdf}"
        assert pdf.with_suffix(".png").is_file(), f"Missing SI figure PNG {pdf.with_suffix('.png')}"
    si_refs = [int(n) for n in re.findall(r"\bS(\d+) Fig\b", si_section)]
    assert si_refs == list(range(1, len(si_refs) + 1)), f"SI references not sequential from S1: {si_refs}"
    assert len(si_refs) == len(si_files), "SI reference count does not match listed SI files"
    # 2026-12-07 (Track B): the same internal-label guard scans the
    # figure art itself, all 15 figure PDFs (9 distinct main figures
    # plus 6 SI figures). Only PDF CONTENT is scanned, never
    # filenames, so clean SI filenames cannot trip it. The
    # false-positive exclusions from the tex guard carry over
    # unchanged: "Lgals3" cannot trip the s1-s4 pattern (the "s3"
    # inside it is preceded by "l", a word character, which the
    # lookbehind forbids), and a GEO accession such as "GSE229022"
    # cannot trip E1/E2 (the "E2" is followed by a digit, so there is
    # no word boundary after it).
    figure_pdfs = sorted({SOURCE.parent / f for f in set(figures)} |
                         {SOURCE.parent / "figures-si" / name for name in si_files})
    assert len(figure_pdfs) == 15, \
        f"Expected 15 figure PDFs to scan, found {len(figure_pdfs)}"
    extractor = "pdftotext" if shutil.which("pdftotext") else "pypdf"
    for pdf_path in figure_pdfs:
        art = extract_pdf_text(pdf_path)
        for pattern, name in forbidden_labels:
            assert not re.search(pattern, art), \
                f"Internal label left in figure art {pdf_path.name}: {name}"
    print(f"PASS: figure art scanned ({len(figure_pdfs)} PDFs via {extractor}); no internal labels")

    sections = re.findall(r"\\section\*\{([^}]+)\}", text)
    expected = ["Abstract", "Introduction", "Materials and Methods", "Results", "Discussion",
                "Conclusions", "Data Availability", "Funding", "Competing Interests",
                "Ethics Statement", "Supporting Information", "References"]
    assert sections == expected, f"Section order mismatch: {sections}"

    residue = [r"reviewer response", r"Phase [0-3]", r"first draft", r"\b[a-f0-9]{40}\b",
               r"\.csv(?::|\b)", r"still running", r"verdict pending", r"reanalysis is pending",
               r"\bnot redone\b", r"\breference.only\b", r"\bsuperseded\b",
               r"\boriginal analysis\b", r"\bthis revision\b"]
    for pattern in residue:
        assert not re.search(pattern, text, re.I), f"Process residue: {pattern}"
    assert "Affiliation: Kavox Labs" in text
    assert "The computational analyses were performed on the Kavox Labs cloud computing infrastructure (Amazon Web Services)." in text
    assert "The author is the founder of Kavox Labs." in text
    assert text.count("Pending author confirmation.") == 0
    assert "pending author confirmation" not in text  # ethics confirmed by author 2026-11-09

    pages = None
    try:
        from pypdf import PdfReader
        pages = len(PdfReader(str(PDF)).pages)
    except ImportError:
        pass
    print(f"PASS: abstract {len(words)} words; nine figures (9 \\includegraphics lines, 9 distinct files); {len(listed)} cited references")
    print(f"PASS: {len(si_files)} SI figures listed, present, and embedded in order; section order, no forbidden dashes, no listed process residue")
    print(f"PDF pages: {pages if pages is not None else 'pypdf unavailable'}")


if __name__ == "__main__":
    sys.exit(main())
