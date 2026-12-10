#!/usr/bin/env python3
"""Configure portable paths in the Bayesian keystroke analysis repository.

Run this file from any directory after placing it at the ROOT of the
STATS_4W03_Final_Project clone (alongside 01_prepare_data.py).

Examples:
  python setup_keystroke_paths.py
  python setup_keystroke_paths.py --data-root ~/projects/keystroke
  python setup_keystroke_paths.py --output-root ~/research/keystroke-results
  python setup_keystroke_paths.py --data-root ../keystroke --output-root ./results
  python setup_keystroke_paths.py --dry-run

The script patches the existing scripts ONCE to use portable helper functions.
Local machine-specific paths are stored in ignored .keystroke_paths.* files.
Re-run to change locations without rewriting the research scripts again.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import sys

OLD_ROOT = "/home/evo/McMaster/keystroke_proj/"
OLD_OUT = OLD_ROOT + "scripts_evo/output"

PY_HELPER = r'''"""Shared, relocatable paths for the keystroke analysis scripts."""
from __future__ import annotations
import json
import os
from pathlib import Path

REPO = Path(__file__).resolve().parent
CONFIG = REPO / ".keystroke_paths.json"


def _config():
    if CONFIG.exists():
        return json.loads(CONFIG.read_text(encoding="utf-8"))
    return {}


def _path(env_name: str, key: str, fallback: Path) -> Path:
    chosen = os.environ.get(env_name) or _config().get(key)
    return Path(chosen).expanduser().resolve() if chosen else fallback.resolve()


def keystroke_data_root() -> Path:
    """Original Parkinson dataset repo (containing data/ and code/)."""
    return _path("KEYSTROKE_DATA_ROOT", "data_root", REPO.parent / "keystroke")


def keystroke_output_root() -> Path:
    """Analysis output folder; created on demand."""
    p = _path("KEYSTROKE_OUTPUT_ROOT", "output_root", REPO / "output")
    p.mkdir(parents=True, exist_ok=True)
    return p
'''

R_HELPER = r'''# Shared paths for R/R Markdown analyses.
# Run setup_keystroke_paths.py once to create .keystroke_paths.R (ignored by Git).
project_dir <- normalizePath(getwd(), mustWork = TRUE)
keystroke_data_root <- file.path(dirname(project_dir), "keystroke")
keystroke_output_root <- file.path(project_dir, "output")
local_config <- file.path(project_dir, ".keystroke_paths.R")
if (file.exists(local_config)) source(local_config, local = TRUE)
if (nzchar(Sys.getenv("KEYSTROKE_DATA_ROOT"))) {
  keystroke_data_root <- path.expand(Sys.getenv("KEYSTROKE_DATA_ROOT"))
}
if (nzchar(Sys.getenv("KEYSTROKE_OUTPUT_ROOT"))) {
  keystroke_output_root <- path.expand(Sys.getenv("KEYSTROKE_OUTPUT_ROOT"))
}
keystroke_output_root <- normalizePath(
  keystroke_output_root, winslash = "/", mustWork = FALSE
)
dir.create(keystroke_output_root, recursive = TRUE, showWarnings = FALSE)
'''

GITIGNORE_BLOCK = '''\n# Local configuration (machine-specific paths)\n.keystroke_paths.json\n.keystroke_paths.R\n'''


def q_r(path: Path) -> str:
    # JSON string quoting is also valid for ordinary R path strings.
    return json.dumps(path.as_posix())


def resolved(path: str | None, fallback: Path) -> Path:
    return (Path(path).expanduser() if path is not None else fallback).resolve()


def find_source(repo: Path) -> Path:
    candidates = [repo.parent, repo.parent / "keystroke", repo.parent / "keystroke_proj"]
    for p in candidates:
        if (p / "data" / "password_metadata.csv").is_file() and (p / "code" / "data_loading.py").is_file():
            return p.resolve()
    return (repo.parent / "keystroke").resolve()


def update_python(content: str, name: str) -> str:
    marker = "from project_paths import keystroke_data_root, keystroke_output_root"
    if marker not in content:
        content, n = re.subn(
            r"(?m)^from pathlib import Path\s*$",
            "from pathlib import Path\n" + marker,
            content, count=1,
        )
        if n != 1:
            raise RuntimeError(f"Unexpected Python layout in {name}: could not locate Path import")
    content = content.replace('default=Path(__file__).resolve().parent.parent', 'default=keystroke_data_root()')
    content = content.replace('default=Path.cwd()', 'default=keystroke_data_root()')
    content = content.replace('root / "scripts_evo" / "output"', 'keystroke_output_root()')
    return content


def update_rmd(content: str, name: str) -> str:
    # 1. For old Markdown image links, make figure paths dynamic as an R chunk.
    # This avoids absolute paths inside Pandoc image references.
    img_re = re.compile(
        r"!\[([^\]]*)\]\(" + re.escape(OLD_OUT) +
        r"/([^\s)]+)\)(?:\{width=([^}]+)\})?"
    )

    def replace_image(m: re.Match[str]) -> str:
        _, image_path, width = m.groups()
        opts = ', echo=FALSE, fig.align="center"'
        if width:
            opts += ', out.width=' + json.dumps(width)
        return ('```{r' + opts + '}\n'
                'knitr::include_graphics(file.path(keystroke_output_root, '
                + json.dumps(image_path) + '))\n```')

    content = img_re.sub(replace_image, content)

    # 2. Handle paste0("/old/root/", "scripts_evo/output/...", ...).
    old_paste = re.compile(
        r'paste0\(\s*' + re.escape('"' + OLD_ROOT + '"') +
        r'\s*,\s*"scripts_evo/output/([^"\n]*)"'
        r'(?:\s*,\s*"([^"\n]*)")?\s*\)'
    )

    def replace_paste(m: re.Match[str]) -> str:
        rel = m.group(1) + (m.group(2) or "")
        return 'file.path(keystroke_output_root, ' + json.dumps(rel) + ')'

    content = old_paste.sub(replace_paste, content)

    # 3. Replace ordinary quoted absolute paths within R code.
    old_literal = re.compile(r'"' + re.escape(OLD_OUT) + r'(?:/([^"\n]*))?"')
    content = old_literal.sub(
        lambda m: ('file.path(keystroke_output_root, ' + json.dumps(m.group(1)) + ')'
                   if m.group(1) else 'keystroke_output_root'),
        content,
    )
    if OLD_ROOT in content:
        raise RuntimeError(f"Unrecognized old absolute project path in {name}; refusing partial rewrite")

    # 4. Rmd: source helper as first statement in the first R chunk.
    source_line = 'source("project_paths.R")'
    if source_line not in content:
        content, n = re.subn(
            r'(```\{r[^\n]*\}\n)',
            lambda m: m.group(1) + source_line + '\n',
            content,
            count=1,
        )
        if n != 1:
            raise RuntimeError(f"No R code chunks found in {name}")
    return content


def update_r(content: str, name: str) -> str:
    old_literal = re.compile(r'"' + re.escape(OLD_OUT) + r'(?:/([^"\n]*))?"')
    content = old_literal.sub(
        lambda m: ('file.path(keystroke_output_root, ' + json.dumps(m.group(1)) + ')'
                   if m.group(1) else 'keystroke_output_root'),
        content,
    )
    if OLD_ROOT in content:
        raise RuntimeError(f"Unrecognized old absolute project path in {name}")
    source_line = 'source("project_paths.R")'
    if source_line not in content:
        # Insert after initial comment block or before first executable statement.
        content = source_line + '\n\n' + content
    return content



def update_inspection_py(content: str) -> str:
    marker = 'from project_paths import keystroke_data_root'
    if marker not in content:
        content = content.replace('from pathlib import Path\n', 'from pathlib import Path\n' + marker + '\n', 1)
    content = content.replace('path = Path("data/week_1.csv.gz")',
                              'path = keystroke_data_root() / "data" / "week_1.csv.gz"')
    return content


def update_notebook(content: str) -> str:
    """Patch the three original absolute paths in the exploratory Jupyter notebook."""
    document = json.loads(content)
    for cell in document.get('cells', []):
        if cell.get('cell_type') != 'code':
            continue
        source = ''.join(cell.get('source', []))
        if OLD_ROOT not in source:
            continue
        source = source.replace(
            'Path("/home/evo/McMaster/keystroke_proj/data/week_1.csv.gz")',
            '(keystroke_data_root() / "data" / "week_1.csv.gz")',
        )
        source = source.replace(
            'Path("/home/evo/McMaster/keystroke_proj")',
            'keystroke_data_root()',
        )
        source = re.sub(
            r'"' + re.escape(OLD_ROOT) + r'"\s*"scripts_evo/output/([^"\n]*)"',
            lambda m: '(keystroke_output_root() / ' + json.dumps(m.group(1)) + ')',
            source,
        )
        if OLD_ROOT in source:
            raise RuntimeError('Unrecognized source path in data_inspection.ipynb')
        marker = 'from project_paths import keystroke_data_root, keystroke_output_root'
        if marker not in source:
            source = marker + '\n' + source
        cell['source'] = source.splitlines(keepends=True)
    return json.dumps(document, indent=1, ensure_ascii=False) + '\n'

def run() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--repo-root', type=str, help='Analysis repository root (defaults to this script directory)')
    parser.add_argument('--data-root', type=str, help='Parkinson source repository root, containing code/ and data/')
    parser.add_argument('--output-root', type=str, help='Where outputs and fitted models are written (default: <analysis-repo>/output)')
    parser.add_argument('--dry-run', action='store_true', help='Print proposed changes without writing anything')
    args = parser.parse_args()

    repo = resolved(args.repo_root, Path(__file__).resolve().parent)
    if not (repo / '01_prepare_data.py').is_file() or not (repo / '11_authentication.Rmd').is_file():
        parser.error(f'{repo} does not look like the analysis repo; expected 01_prepare_data.py and 11_authentication.Rmd')
    previous = {}
    config_path = repo / '.keystroke_paths.json'
    if config_path.is_file():
        try:
            previous = json.loads(config_path.read_text(encoding='utf-8'))
        except (ValueError, OSError):
            parser.error(f'Invalid config file: {config_path}')
    source = resolved(args.data_root or previous.get('data_root'), find_source(repo))
    output = resolved(args.output_root or previous.get('output_root'), repo / 'output')
    valid_source = ((source / 'data' / 'password_metadata.csv').is_file()
                    and (source / 'code' / 'data_loading.py').is_file())

    changes: dict[Path, str] = {}
    files: list[Path] = list(repo.glob('*.py')) + list(repo.glob('*.Rmd')) + list(repo.glob('*.rmd')) + list(repo.glob('*.R')) + list(repo.glob('*.ipynb'))
    for path in files:
        if path.name in {'setup_keystroke_paths.py', 'project_paths.py', 'project_paths.R', '.keystroke_paths.R'}:
            continue
        before = path.read_text(encoding='utf-8')
        if path.name in ('01_prepare_data.py', '02_explore_keystrokes.py', '03_adjust_for_transitions.py'):
            after = update_python(before, path.name)
        elif path.name == 'data_inspection.py':
            after = update_inspection_py(before)
        elif path.name == 'data_inspection.ipynb':
            after = update_notebook(before)
        elif path.suffix.lower() == '.rmd':
            after = update_rmd(before, path.name)
        elif path.suffix == '.R':
            after = update_r(before, path.name)
        else:
            after = before
        if after != before:
            changes[path] = after

    for name, text in [('project_paths.py', PY_HELPER), ('project_paths.R', R_HELPER)]:
        dest = repo / name
        if not dest.exists() or dest.read_text(encoding='utf-8') != text:
            changes[dest] = text

    gitignore = repo / '.gitignore'
    existing = gitignore.read_text(encoding='utf-8') if gitignore.exists() else ''
    if '.keystroke_paths.json' not in existing or '.keystroke_paths.R' not in existing:
        changes[gitignore] = existing.rstrip('\n') + '\n' + GITIGNORE_BLOCK

    local_json = repo / '.keystroke_paths.json'
    local_r = repo / '.keystroke_paths.R'
    json_text = json.dumps({'data_root': source.as_posix(), 'output_root': output.as_posix()}, indent=2) + '\n'
    r_text = ('# Local paths, generated by setup_keystroke_paths.py. Do not commit.\n'
              + 'keystroke_data_root <- ' + q_r(source) + '\n'
              + 'keystroke_output_root <- ' + q_r(output) + '\n')
    for dest, text in [(local_json, json_text), (local_r, r_text)]:
        if not dest.exists() or dest.read_text(encoding='utf-8') != text:
            changes[dest] = text

    print('Analysis repo:', repo)
    print('Upstream data/code:', source, '(FOUND)' if valid_source else '(NOT FOUND YET)')
    print('Output folder:', output)
    print('Files to update:', len(changes))
    for filename in sorted(changes):
        print(' -', filename.relative_to(repo))
    if args.dry_run:
        print('Dry run only: no files changed.')
        return 0
    # Validate *all* updates above before writing any of them.
    output.mkdir(parents=True, exist_ok=True)
    for path, text in changes.items():
        path.write_text(text, encoding='utf-8')
    print('\nSetup complete. It is safe to run this script again to change paths.')
    if not valid_source:
        print('Warning: upstream Parkinson repo is not available at the configured data root.')
        print('Re-run with --data-root /path/to/keystroke after cloning it.')
    print('\nNext steps (from the analysis repo):')
    print('  python 01_prepare_data.py --password action')
    print('  python 02_explore_keystrokes.py --password action')
    print('  python 03_adjust_for_transitions.py --password action')
    print('  Rscript -e "rmarkdown::render(\'04_prior_predictive_simulation.rmd\')"')
    print('\nCheck generated files in:', output)
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(run())
    except (OSError, RuntimeError, ValueError) as exc:
        print('Setup failed:', exc, file=sys.stderr)
        raise SystemExit(1)
