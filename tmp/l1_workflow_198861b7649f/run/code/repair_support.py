"""Read-only validation of the separately installed SuSiE resume code."""
import json
from pathlib import Path

REPAIR_ID='l1_susie_resume_2026-11-19'

def validate_install(root,here,b):
    expected=root/'repairs'/REPAIR_ID
    if here.resolve()!=expected.resolve():raise RuntimeError('Run the installed resume runtime')
    b.verify_code(here)
    receipt=b.read(here/'INSTALL_DONE.json');state=b.read(here/'install_state.json')
    if receipt['state_sha256']!=b.digest(here/'install_state.json') or receipt['code_sha256']!=b.digest(here/'SHA256SUMS'):
        raise RuntimeError('Resume installation changed')
    if state['config_sha256']!=b.digest(root/'config.json') or state['baseline_manifest_sha256']!=b.digest(root/'code/SHA256SUMS'):
        raise RuntimeError('Original run identity changed')
    return state

def current_records(root,records,here,b):
    old=set(validate_install(root,here,b)['legacy_job_keys'])
    return [j for j in records if j['key'] not in old]

def verify_environment(root,here,b):
    record=b.read(here/'environment/ENV_READY.json')
    if record['config_sha256']!=b.digest(root/'config.json'):
        raise RuntimeError('Environment belongs to another run')
    for path,sha in record['sha256'].items():
        if b.digest(Path(path))!=sha:raise RuntimeError('Slider environment changed: '+path)
    return record
