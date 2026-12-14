#!/usr/bin/env python3
"""Select the exact 901 heatmap proteins from a directory or ZIP of sumstats.
Python >=3.9, standard library only. Checks only unless --run is supplied.
"""
import argparse
import csv
from pathlib import Path
import shutil
import zipfile


def select(names, candidates, suffix):
    wanted = set(names)
    matches = {}
    for basename, value in candidates:
        if basename.startswith('._') or not basename.endswith(suffix):
            continue
        protein = basename[:-len(suffix)]
        if protein not in wanted:
            continue
        if protein in matches:
            raise ValueError(f'Multiple input files match {protein}; use a narrower source directory')
        matches[protein] = value
    missing = [name for name in names if name not in matches]
    if missing:
        raise ValueError(f'{len(missing)} proteins missing: {", ".join(missing)}. '
                         'Check --suffix; matching is exact and case-sensitive.')
    return matches


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True, help='Directory (searched recursively) or ZIP containing protein sumstats')
    p.add_argument('--list', dest='protein_list', type=Path, default=Path(__file__).resolve().with_name('proteins_901.txt'))
    p.add_argument('--suffix', default='_munged.sumstats.gz', help='Exact text after the protein name; default: _munged.sumstats.gz')
    p.add_argument('--out', type=Path, default=Path('selected_proteins_901'), help='Must be a new directory')
    p.add_argument('--copy', action='store_true', help='Copy directory inputs instead of creating absolute symlinks; ZIP inputs are always extracted')
    p.add_argument('--run', action='store_true', help='Create selected files and manifest; without this, only validate')
    a = p.parse_args()
    if not a.suffix or '/' in a.suffix or '\\' in a.suffix:
        p.error('--suffix must be a nonempty filename suffix')
    names = a.protein_list.read_text().splitlines()
    if len(names) != 901 or len(set(names)) != 901 or any(not n or n != n.strip() for n in names):
        p.error('Protein list must contain exactly 901 unique, nonempty names')
    source = a.source.expanduser().resolve()
    is_zip = source.is_file() and zipfile.is_zipfile(source)
    if source.is_dir():
        candidates = [(f.name, f.resolve()) for f in source.rglob('*')
                      if f.is_file() and '__MACOSX' not in f.parts]
    elif is_zip:
        with zipfile.ZipFile(source) as z:
            candidates = [(Path(i.filename).name, i.filename) for i in z.infolist()
                          if not i.is_dir() and '__MACOSX' not in i.filename.split('/')]
    else:
        p.error('--source must be an existing directory or ZIP archive')
    try:
        matches = select(names, candidates, a.suffix)
    except ValueError as e:
        p.error(str(e))
    print(f'Matched all 901 proteins; other proteins will be excluded.')
    if not a.run:
        print('Validation only; no files written. Add --run to create the selection.')
        return
    out = a.out.expanduser().resolve()
    if out.exists():
        p.error('--out already exists; choose a new directory to avoid mixing selections')
    if source.is_dir() and (out == source or source in out.parents):
        p.error('Choose --out outside --source, so future recursive scans cannot pick up the selection')
    out.mkdir(parents=True)
    zip_source = zipfile.ZipFile(source) if is_zip else None
    try:
        for name in names:
            basename = Path(matches[name]).name
            dest = out / basename
            if zip_source:
                # Flatten archive paths, including any ../ components.
                with zip_source.open(matches[name]) as src, dest.open('wb') as dst:
                    shutil.copyfileobj(src, dst)
            elif a.copy:
                shutil.copy2(matches[name], dest)
            else:
                dest.symlink_to(matches[name])
    finally:
        if zip_source:
            zip_source.close()
    with (out / 'proteins.tsv').open('w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['id', 'sumstats'])
        for name in names:
            # Keep the selected path rather than resolving symlinks to the full set.
            writer.writerow([name, str(out / Path(matches[name]).name)])
    (out / 'proteins_901.txt').write_text('\n'.join(names) + '\n')
    print(f'Created exactly 901 selected sumstats in {out}')
    print(f'Manifest: {out / "proteins.tsv"}')
    print('Use this directory or manifest as the protein input for your LDSC workflow.')


if __name__ == '__main__':
    main()
