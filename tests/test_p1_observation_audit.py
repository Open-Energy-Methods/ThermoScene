import csv
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from check_p1_observations import audit, FIELDS


def write_log(tmp_path, rows):
    path = tmp_path / 'observations.csv'
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    return path


def example(**changes):
    # Synthetic test fixtures, not measurements.
    row = dict(session_id='fixture', timestamp_iso8601='2026-01-01T10:00:00+01:00',
               location_label='room A', surface_description='matte wall', app_version='fixture',
               emissivity_setting='0.95', ambient_C='21', contact_reference_C='20',
               displayed_surface_C='21', measurement_method='point', source_filename='fixture.txt', notes='')
    row.update(changes)
    return row


def test_empty_template_is_not_evidence():
    result = audit(ROOT / 'data/templates/p1_building_observations.csv')
    assert result['status'] == 'empty'
    assert result['row_count'] == 0
    assert not result['experimental_validation_established']


def test_reference_presence_separated(tmp_path):
    result = audit(write_log(tmp_path, [example(), example(contact_reference_C='', timestamp_iso8601='2026-01-01T10:01:00+01:00')]))
    assert result['status'] == 'records_present'
    assert result['reference_present_count'] == 1
    assert result['reference_missing_count'] == 1
    assert not result['experimental_validation_established']


@pytest.mark.parametrize('changes', [
    {'timestamp_iso8601': '2026-01-01T10:00:00'},
    {'emissivity_setting': '1.01'},
    {'displayed_surface_C': 'nan'},
    {'ambient_C': '-274'},
    {'source_filename': ''},
])
def test_invalid_records_are_rejected(tmp_path, changes):
    result = audit(write_log(tmp_path, [example(**changes)]))
    assert result['status'] == 'invalid'
    assert result['valid_row_count'] == 0


def test_duplicate_timestamp_with_different_offset(tmp_path):
    result = audit(write_log(tmp_path, [example(), example(timestamp_iso8601='2026-01-01T09:00:00Z')]))
    assert result['status'] == 'invalid'
    assert any('duplicate' in msg for msg in result['errors'])


def test_malformed_header(tmp_path):
    path = tmp_path / 'broken.csv'
    path.write_text('foo,bar\n1,2\n')
    with pytest.raises(ValueError, match='header'):
        audit(path)
