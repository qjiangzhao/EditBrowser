"""EditBrowser: a desktop genome browser."""

import os as _os

# called GenomeFlow until November 2026 and GenomeBrowser until December 2026: their
# environment settings (GENOMEBROWSER_X, GENOMEFLOW_X) still work as EDITBROWSER_X
for _old in ("GENOMEBROWSER_", "GENOMEFLOW_"):
    for _k, _v in list(_os.environ.items()):
        if _k.startswith(_old):
            _os.environ.setdefault("EDITBROWSER_" + _k[len(_old):], _v)
del _old

__version__ = "1.1.0"
