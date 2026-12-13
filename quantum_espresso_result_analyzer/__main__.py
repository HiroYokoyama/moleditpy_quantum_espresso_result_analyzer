"""Entry point for ``moleditpy -r quantum_espresso_result_analyzer`` and ``python -m``."""

import sys

from .cli import main

sys.exit(main())
