"""Translate known W001 reference labels to the manuscript convention exactly once."""
import hashlib

LEGACY_TO_MANUSCRIPT = {
    'W001-S05': 'W001-S01',
    'W001-S04': 'W001-S02',
    'W001-S02': 'W001-S03',
    'W001-S03': 'W001-S04',
    'W001-S01': 'W001-S05',
}

# The two schemes use the same five strings. Check all 389 genome IDs,
# accession lists and input labels before applying this non-idempotent map.
_LEGACY = 'd8925266807fb42c3c0ad1f759a7e5759718853ea162c135b657904c72b7e58e'
_MANUSCRIPT = '4ca942876307609348dddb6c09fdcb0e4ea5f6cea41fc24b48bdbfe27d508d3c'


def _signature(rows):
    lines = (f'{g}\t{a}\t{s}\n' for g, a, s in rows.itertuples(index=False, name=None))
    return hashlib.sha256(''.join(sorted(lines)).encode()).hexdigest()


def manuscript_subgroups(refs):
    """Return the reference table and label provenance before any exclusions."""
    mask = refs['W_group'].eq('W001')
    cols = ['genome_id', 'accessions', 'subgroup']
    key = _signature(refs.loc[mask, cols])
    if key == _MANUSCRIPT:
        return refs, 'manuscript'
    if key != _LEGACY:
        return refs, 'as_supplied'
    result = refs.copy()
    result.loc[mask, 'subgroup'] = refs.loc[mask, 'subgroup'].map(LEGACY_TO_MANUSCRIPT)
    if _signature(result.loc[mask, cols]) != _MANUSCRIPT:
        raise ValueError('W001 label conversion failed the manuscript membership check.')
    return result, 'manuscript_from_v1.0.0'
