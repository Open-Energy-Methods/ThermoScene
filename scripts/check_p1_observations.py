"""Check provenance and completeness of civilian building observation logs.

This is a record-quality gate, not a sensor calibration or validation routine.
No missing readings are imputed and no measurement accuracy is inferred.
"""
import argparse
import csv
import json
import math
from datetime import datetime
from pathlib import Path

FIELDS = (
    'session_id', 'timestamp_iso8601', 'location_label', 'surface_description',
    'app_version', 'emissivity_setting', 'ambient_C', 'contact_reference_C',
    'displayed_surface_C', 'measurement_method', 'source_filename', 'notes',
)
REQUIRED = (
    'session_id', 'timestamp_iso8601', 'location_label', 'surface_description',
    'app_version', 'emissivity_setting', 'displayed_surface_C',
    'measurement_method', 'source_filename',
)


def audit(path):
    errors = []
    rows = 0
    paired = 0
    unpaired = 0
    sessions = set()
    seen = set()
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != list(FIELDS):
            raise ValueError('CSV header does not match the published observation template')
        for line, row in enumerate(reader, 2):
            rows += 1
            before = len(errors)
            if None in row or any(v is None for v in row.values()):
                errors.append(f'line {line}: incorrect number of columns')
                continue
            row = {k: v.strip() for k, v in row.items()}
            for k in REQUIRED:
                if not row[k]:
                    errors.append(f'line {line}: missing {k}')
            try:
                timestamp = datetime.fromisoformat(row['timestamp_iso8601'].replace('Z', '+00:00'))
                if timestamp.utcoffset() is None:
                    raise ValueError
            except ValueError:
                errors.append(f'line {line}: timestamp must be ISO 8601 with timezone')
                timestamp = None
            for k in ('emissivity_setting', 'ambient_C', 'contact_reference_C', 'displayed_surface_C'):
                if not row[k]:
                    continue
                try:
                    value = float(row[k])
                    if not math.isfinite(value):
                        raise ValueError
                    if k == 'emissivity_setting' and not 0 < value <= 1:
                        raise ValueError
                    if k != 'emissivity_setting' and value < -273.15:
                        raise ValueError
                except ValueError:
                    errors.append(f'line {line}: invalid {k}')
            if timestamp is not None:
                key = (row['session_id'], timestamp, row['location_label'], row['surface_description'], row['measurement_method'])
                if key in seen:
                    errors.append(f'line {line}: duplicate observation key')
                seen.add(key)
            if len(errors) == before:
                sessions.add(row['session_id'])
                if row['contact_reference_C']:
                    paired += 1
                else:
                    unpaired += 1
    return {
        'status': 'invalid' if errors else ('empty' if not rows else 'records_present'),
        'row_count': rows,
        'valid_row_count': paired + unpaired,
        'session_count': len(sessions),
        'reference_present_count': paired,
        'reference_missing_count': unpaired,
        'errors': errors,
        'experimental_validation_established': False,
        'limitations': 'Checks CSV structure only; source files, reference instrument uncertainty and measurement conditions require manual review.',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    try:
        report = audit(args.csv)
    except (ValueError, OSError, csv.Error) as exc:
        parser.exit(2, f'Observation audit failed: {exc}\n')
    payload = json.dumps(report, indent=2, allow_nan=False) + '\n'
    if args.output:
        args.output.write_text(payload, encoding='utf-8')
    else:
        print(payload, end='')
    return 0 if report['status'] == 'records_present' else 1


if __name__ == '__main__':
    raise SystemExit(main())
