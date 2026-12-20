"""Source-bound claim auditor for docs/thesis and docs/studies."""
from __future__ import annotations

import argparse
import pathlib
import re
import sys
from urllib.parse import unquote


def audit_docs(docs_root: pathlib.Path) -> list[str]:
    errors: list[str] = []
    md_files = sorted(docs_root.rglob("*.md"))
    if not md_files:
        return ["No markdown files found under docs/"]

    # A link title is not part of the destination. Angle brackets let a
    # destination contain spaces without encoding them.
    link_re = re.compile(
        r"""\[[^\]]+\]\((<[^>\r\n]+>|[^)\s<>]+)"""
        r"""(?:[ \t]+(?:"[^"\r\n]*"|'[^'\r\n]*'|\([^()\r\n]*\)))?[ \t]*\)"""
    )
    for md in md_files:
        text = md.read_text(encoding="utf-8")
        if "\u2014" in text:
            errors.append(f"Forbidden em-dash found in {md}")
        for match in link_re.finditer(text):
            target = match.group(1)
            if target.startswith("<"):
                target = target[1:-1]
            target = target.split("#", 1)[0]
            if not target or target.startswith(("http://", "https://", "mailto:")):
                continue
            resolved = (md.parent / unquote(target)).resolve()
            if not resolved.exists():
                errors.append(f"Broken relative link in {md}: {target}")
    return errors


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify thesis/study links and prose hygiene")
    parser.add_argument("--docs", type=pathlib.Path, default=pathlib.Path("docs"))
    args = parser.parse_args()
    errs = audit_docs(args.docs)
    if errs:
        for e in errs:
            print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)
    print(f"Audited docs under {args.docs}: all links valid and prose clean.")


if __name__ == "__main__":
    main()
