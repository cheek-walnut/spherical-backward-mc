"""Names used by transport runs and their archived output directories."""

# Earlier runs used a short directory name for each estimator.
LEGACY_NAMES = {
    'unguided': 'T1',
    'guided-1pass': 'T2a',
    'guided-3pass': 'T2p3',
    'guided-5pass': 'T2s',
    'guided-10pass': 'T2p10',
    'engine-moments': 'T2b',
}
_ALIASES = {old: name for name, old in LEGACY_NAMES.items()}


def estimator_name(value):
    """Return the public name. CLI parsers restrict the methods available for each run."""
    return _ALIASES.get(value, value)


def run_files(root, method, pattern, tag=''):
    """Read both directory spellings, rejecting duplicate runs instead of counting them twice."""
    files = {}
    for spelling in (method, LEGACY_NAMES[method]):
        directory = root / (spelling + tag)
        for path in directory.glob(pattern):
            relative = path.relative_to(directory)
            if relative in files:
                raise ValueError(f'E_DUPLICATE_RUN: {files[relative]} and {path}')
            files[relative] = path
    return [files[name] for name in sorted(files)]
