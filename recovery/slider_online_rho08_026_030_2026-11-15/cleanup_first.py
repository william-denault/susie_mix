"""Finish only the existing, reviewed old-slider archive before resuming EM."""
import importlib.util
import os
import sys
from pathlib import Path
from support import read, atomic, digest, verify_manifest

EXPECTED_FILES = 2663744


def archive_for(branch):
    project = Path(read(branch/'config.json')['source'])
    return project.parent/'susie_mix_archives/slider_cleanup_000_022_2026-11-13'


def completed(archive):
    marker = archive/'COMPLETE.json'
    if not marker.exists(): return False
    x = read(marker)
    if (x.get('current_restart_verified') is not True or x.get('directories_removed') != 0 or
        x.get('protected_iterations') != '023 and later' or
        x.get('summary', {}).get('files') != EXPECTED_FILES or
        x.get('summary', {}).get('removed') != EXPECTED_FILES):
        raise RuntimeError('Cleanup completion certificate differs from the reviewed scope')
    return True


def check_plan(branch, archive, state):
    project = Path(read(branch/'config.json')['source'])
    plan = read(archive/'PLAN.json')
    if (plan.get('project') != str(project) or plan.get('progress') != 196 or
        plan.get('keep_all_directories') is not True or plan.get('protected_iterations') != '023 and later' or
        plan.get('summary', {}).get('files') != EXPECTED_FILES or
        not 0 < plan.get('summary', {}).get('logical_bytes', 0) < 6*1024**3):
        raise RuntimeError('Cleanup plan differs from the reviewed 2,663,744-file plan')
    fingerprint = digest(archive/'PLAN.json'); target = state/'cleanup_plan_fingerprint.json'
    if target.exists() and read(target)['sha256'] != fingerprint:
        raise RuntimeError('Cleanup PLAN.json changed since this restart began')
    if not target.exists(): atomic(target, dict(sha256=fingerprint, files=EXPECTED_FILES))


def ensure(branch, mb, bundle):
    import upgrade
    archive = archive_for(branch); state = upgrade.state_dir(branch)
    if completed(archive):
        print('Previously planned archive cleanup is already complete.', flush=True)
        return
    check_plan(branch, archive, state)
    if int(mb.csvrows(branch/'progress.csv')[0]['stage']) != 196:
        raise RuntimeError('Cleanup requires the unchanged stage-196 checkpoint')
    cleanup = bundle/'cleanup'
    verify_manifest(cleanup, (cleanup/'SHA256SUMS').read_bytes())
    spec = importlib.util.spec_from_file_location('rho08_reviewed_cleanup', cleanup/'cleanup.py')
    engine = importlib.util.module_from_spec(spec); spec.loader.exec_module(engine)
    launch = read(bundle/'launch.json')

    def quiet_queue():
        # Exempt only our gate, its verified afterany watchdog and a controller
        # explicitly held by this transaction. Other workflows stay untouched.
        for row in mb.queue():
            job = row['job']
            if job == os.environ.get('SLURM_JOB_ID'): continue
            if job == launch['watchdog']:
                info = upgrade.details(job)
                if (info.get('JobName') == 'slide_rho08_recover' and
                    info.get('UserId', '').split('(')[0] == os.environ['USER'] and
                    info.get('WorkDir') == str(bundle) and info.get('Command') == str(bundle/'recover_job') and
                    info.get('JobState') == 'PENDING' and ('afterany:'+launch['gate']) in info.get('Dependency', '')):
                    continue
            if (state/'hold.json').exists() and job == read(state/'hold.json')['job']:
                info = upgrade.details(job); upgrade.identity(info, branch, mb)
                if info.get('JobState') == 'PENDING' and info.get('Priority') == '0': continue
            raise RuntimeError('Keep other jobs stopped during the existing cleanup: '+str(row))

    engine.quiet_queue = quiet_queue
    project = Path(read(branch/'config.json')['source'])
    previous = sys.argv
    try:
        sys.argv = [str(cleanup/'cleanup.py'), 'apply', '--project', str(project), '--archive', str(archive)]
        print('Finishing existing archive plan: 2,663,744 old files; iterations 023 onward preserved.', flush=True)
        engine.main()
    finally:
        sys.argv = previous
    if not completed(archive): raise RuntimeError('Cleanup did not certify completion; EM remains paused')
    print('Verified old-file cleanup complete; now updating the EM schedule.', flush=True)
