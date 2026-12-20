import re, sys, pathlib
root = pathlib.Path(sys.argv[1])
files = ["team_ui", "curation_report", "gene_editor", "contig_view", "team_safety",
         "overview_view", "tandem_view", "dotplot_view"]
pat = re.compile(r"(QApplication|QGuiApplication)\.setOverrideCursor\(Qt\.CursorShape\.(WaitCursor|BusyCursor)\)")
for f in files:
    p = root / "editbrowser/widgets" / (f + ".py")
    s = p.read_text()
    n = len(pat.findall(s))
    s2 = pat.sub(lambda m: m.group(1) + ".setOverrideCursor(busy_cursor())", s)
    # local import right before each use keeps module import order untouched
    s2 = re.sub(r"^([ \t]*)((?:QApplication|QGuiApplication)\.setOverrideCursor\(busy_cursor\(\)\))",
                r"\1from editbrowser.ui.busy_cursor import busy_cursor\n\1\2", s2, flags=re.M)
    p.write_text(s2)
    print(f, n)
