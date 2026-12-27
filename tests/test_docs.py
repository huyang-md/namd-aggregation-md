"""Repository hygiene: encoding, syntax, no personal data, CLI entry points."""
import os
import re
import subprocess
import sys
import unittest


def _read(path, encoding="utf-8", errors="replace"):
    with open(path, encoding=encoding, errors=errors) as fh:
        return fh.read()

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
SCRIPTS = os.path.join(ROOT, "scripts")

# Anything that must not appear in a public repository. Only rules that carry no
# private terms themselves live here: a Windows user directory, in the escaped form
# Python prints it and in plain form (a "<you>" placeholder is allowed). The terms
# that are private to the maintainer's own work -- system names, paths, numbers --
# belong in tests/forbidden.local.txt, one Python regular expression per line; that
# file is never committed (see .gitignore), and without it only the rules here run.
FORBIDDEN = [re.compile(r"[A-Za-z]:\\\\Users\\\\"),
             re.compile(r"[A-Za-z]:\\Users\\[^\\<>]")]
_LOCAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "forbidden.local.txt")
if os.path.exists(_LOCAL):
    with open(_LOCAL, encoding="utf-8") as _fh:
        FORBIDDEN += [re.compile(line.rstrip("\r\n")) for line in _fh
                      if line.strip() and not line.lstrip().startswith("#")]


def walk(exts=None):
    for dirpath, dirnames, files in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in (".git", "__pycache__", "tests")]
        for f in files:
            if exts and not f.endswith(exts):
                continue
            yield os.path.join(dirpath, f)


def _flagged(line):
    """Whether any forbidden rule matches this line. The matching text is never
    reported, so that a failure cannot paste a private term into a CI log."""
    return any(rx.search(line) for rx in FORBIDDEN)


class TestEncoding(unittest.TestCase):
    def test_text_files_are_utf8_without_bom(self):
        bad = []
        for p in walk((".md", ".py", ".txt")):
            with open(p, "rb") as fh:
                raw = fh.read()
            if raw.startswith(b"\xef\xbb\xbf"):
                bad.append(f"{os.path.relpath(p, ROOT)}: BOM at start")
                continue
            try:
                txt = raw.decode("utf-8")
            except UnicodeDecodeError:
                bad.append(f"{os.path.relpath(p, ROOT)}: not UTF-8")
                continue
            if "\ufeff" in txt:
                bad.append(f"{os.path.relpath(p, ROOT)}: BOM inside")
        self.assertEqual(bad, [])

    def test_license_is_the_verbatim_gpl(self):
        text = _read(os.path.join(ROOT, "LICENSE"))
        self.assertIn("GNU GENERAL PUBLIC LICENSE", text)
        self.assertIn("Version 3, 29 June 2007", text)
        self.assertIn("END OF TERMS AND CONDITIONS", text)
        # the license text must not be modified
        self.assertNotIn("Copyright (C) 2026", text)


class TestNoPersonalData(unittest.TestCase):
    def test_the_rules_catch_what_they_are_for(self):
        # the guard itself must work: a user directory in either form is flagged,
        # a placeholder for one is not
        self.assertTrue(_flagged(r'"outdir": "C:\\Users\\someone\\runs"'))
        self.assertTrue(_flagged(r'open(r"C:\Users\someone\x.psf")'))
        self.assertFalse(_flagged(r'setx TOOLS "C:\Users\<you>\Scripts"'))

    def test_no_forbidden_strings(self):
        hits = []
        for p in walk((".md", ".py", ".txt")):
            with open(p, encoding="utf-8", errors="replace") as fh:
                for i, line in enumerate(fh, 1):
                    if _flagged(line):
                        hits.append(f"{os.path.relpath(p, ROOT)}:{i}")
        self.assertEqual(hits, [])


class TestSyntax(unittest.TestCase):
    def test_every_script_compiles(self):
        for f in sorted(os.listdir(SCRIPTS)):
            if not f.endswith(".py"):
                continue
            path = os.path.join(SCRIPTS, f)
            with open(path, encoding="utf-8") as fh:
                src = fh.read()
            try:
                compile(src, path, "exec")
            except SyntaxError as exc:
                self.fail(f"{f} does not compile: {exc}")

    def test_every_script_has_a_docstring(self):
        for f in sorted(os.listdir(SCRIPTS)):
            if not f.endswith(".py"):
                continue
            src = _read(os.path.join(SCRIPTS, f))
            # module docstring appears after the licence header block
            body = "\n".join(l for l in src.splitlines() if not l.startswith("#"))
            self.assertTrue(body.lstrip().startswith(('"""', "'''")),
                            f"{f} has no module docstring")


class TestEntryPoints(unittest.TestCase):
    """Each tool must answer --help with exit 0, so an install problem surfaces early."""

    TOOLS = ["pipeline", "scaffold", "inspect_molecule", "preflight", "restart",
             "inspect_traj", "aggregate", "analyze", "compare_systems", "study_report"]

    def test_help_exits_zero(self):
        for tool in self.TOOLS:
            path = os.path.join(SCRIPTS, f"{tool}.py")
            r = subprocess.run([sys.executable, path, "--help"],
                               capture_output=True, text=True, timeout=120)
            self.assertEqual(r.returncode, 0, f"{tool} --help failed: {r.stderr[:300]}")

    def test_help_survives_a_western_console(self):
        """--help must not depend on what the console can encode.

        Circled digits in a module docstring crashed pipeline.py --help with
        UnicodeEncodeError on a Western-locale Windows console (cp1252); a
        Chinese console happened to carry those glyphs, so it only surfaced
        in CI. PYTHONIOENCODING forces that encoding on any platform.
        """
        env = dict(os.environ, PYTHONIOENCODING="cp1252")
        for tool in self.TOOLS:
            path = os.path.join(SCRIPTS, f"{tool}.py")
            r = subprocess.run([sys.executable, path, "--help"],
                               capture_output=True, timeout=120, env=env)
            stderr = r.stderr.decode("utf-8", "replace")
            self.assertEqual(r.returncode, 0,
                             f"{tool} --help failed on a cp1252 console: {stderr[:300]}")

    def test_modules_import(self):
        sys.path.insert(0, SCRIPTS)
        for tool in self.TOOLS:
            __import__(tool)


class TestDocs(unittest.TestCase):
    def test_referenced_docs_exist(self):
        for md in ("README.md", "SKILL.md"):
            text = _read(os.path.join(ROOT, md))
            for target in re.findall(r"\]\((docs/[^)]+\.md)\)", text):
                self.assertTrue(os.path.exists(os.path.join(ROOT, target)),
                                f"{md} links to missing {target}")

    def test_license_mentioned(self):
        text = _read(os.path.join(ROOT, "README.md"))
        self.assertIn("GPL-3.0", text)
        self.assertIn("Copyright (C) 2026", text)


if __name__ == "__main__":
    unittest.main(verbosity=2)