"""Select and validate standalone current reference libraries."""

# Library paths
import json
from pathlib import Path

from common import fingerprint



def read_json(path):
    value = json.loads(Path(path).read_text())
    if not isinstance(value, dict):
        raise ValueError('Expected a library metadata object: ' + str(path))
    return value


def checked_catalog(path):
    value = read_json(path)
    if value.get('status') != 'complete' or value.get('identity') != fingerprint(value.get('context')):
        raise RuntimeError('Invalid published catalog: ' + str(path))
    return value


def select_library(cfg, choice=None):
    cfg = dict(cfg)
    configured = Path(cfg.get('selected_library_root') or cfg['library_dir']).absolute()
    selected = Path(choice).expanduser() if choice else configured
    if choice and not selected.is_absolute():
        if len(selected.parts) != 1 or selected.name in ('.', '..'):
            raise ValueError('--library must be a sibling name (lib/lib0) or an absolute path')
        selected = configured.parent / selected
    selected = selected.absolute()
    alias = selected.name
    # Separate results for a nondefault library; frozen configs retain this scope.
    if cfg.get('selected_library_root') != str(selected):
        if choice and alias != 'lib':
            cfg['output_dir'] = str(Path(cfg['output_dir']).with_name('species.' + alias))
        cfg['work_dir'] = str(Path(cfg['work_dir']) / 'libraries' / alias)
    cfg.update(selected_library_root=str(selected), library_alias=alias,
               library_dir=str(selected), parallel_reference_dir=None,
               group_library_dir=str(selected / 'group'))
    manifest = selected / 'library.json'
    if manifest.exists():
        raise RuntimeError('Only standalone current libraries are supported; build a new library')
    cfg.update(db_dir=str(Path(cfg['library_dir']) / 'index'),
               prepared_dir=str(Path(cfg['library_dir']) / 'prepared'),
               taxonomy_dir=str(Path(cfg['library_dir']) / 'global/taxonomy'),
               database_layout='partitioned', storage_layout='separated')
    return cfg


def prepared_catalog(base):
    base = Path(base).absolute()
    value = checked_catalog(base / 'catalog.json')
    if Path(value['taxonomy_dir']) != base / 'global/taxonomy':
        raise RuntimeError('Prepared catalog paths changed; rebuild the library')
    return value


def union_snapshot(base, work_dir, *, full=False):
    from partitioned_build import validate_snapshot
    base = Path(base).absolute()
    value = checked_catalog(base / 'index/database.json')
    if Path(value['db_dir']) != base / 'index':
        raise RuntimeError('Index paths changed; rebuild the library')
    return validate_snapshot(value, full=full)


# Named group indexes inside one reference library; separate run outputs.
INDEX_NAMES = ('optimized', 'full')


def select_index(cfg, name=None):
    cfg = dict(cfg)
    name = name or cfg.get('index_use', 'optimized')
    if name not in INDEX_NAMES:
        raise ValueError('--index-use must be optimized or full')
    base = Path(cfg['library_dir']).expanduser().absolute()
    if (base / 'library.json').exists():
        raise RuntimeError('A standalone lib is required; the former lib/lib0 bundle must be consolidated first')
    work = Path(cfg.get('index_base_work_dir') or cfg['work_dir'])
    output = Path(cfg.get('index_base_output_dir') or cfg['output_dir'])
    cfg.update(index_use=name, index_base_work_dir=str(work), index_base_output_dir=str(output),
               library_dir=str(base), parallel_reference_dir=None, storage_layout='separated',
               database_layout='partitioned', db_dir=str(base/'index'),
               prepared_dir=str(base/'prepared'), taxonomy_dir=str(base/'global/taxonomy'),
               group_library_dir=str(base/'group'/'optimized'),
               group_estimate_source=str(base/'group/optimized'),
               group_routing='full' if name=='full' else 'compact',
               work_dir=str(work/'indices'/name), output_dir=str(output/name))
    for key, path in [('source_preparation_identity',base/'catalog.json'),
                      ('source_full_index_identity',base/'index/database.json')]:
        if path.exists():
            identity=checked_catalog(path)['identity']
            if cfg.get(key,identity)!=identity:
                raise RuntimeError('Selected library changed since its configuration was frozen: '+key)
            cfg[key]=identity
    return cfg
