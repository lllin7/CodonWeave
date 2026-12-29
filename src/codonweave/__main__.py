"""Allow ``python -m codonweave``."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())

