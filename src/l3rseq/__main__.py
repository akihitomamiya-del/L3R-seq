"""Enable ``python -m l3rseq`` as a shortcut for ``python -m l3rseq.tail_correct``.

``python -m l3rseq`` runs step 09, the first step that was written in
Python. The other modules with a command line are run by their own name:
``l3rseq.export_csv`` (step 10), ``l3rseq.count`` (step 11),
``l3rseq.discover_introns`` and ``l3rseq.config``. The ``L3Rseq`` script
and the Snakefile call them that way.
"""

from __future__ import annotations

import sys

from l3rseq.tail_correct import main

if __name__ == "__main__":
    sys.exit(main())
