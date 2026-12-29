"""Audit and summarize the paired CYP4F11 results. Run from the susie_mix root."""
import argparse
from hashlib import md5, sha256
from pathlib import Path
import re
import zipfile

import pandas as pd

BASE = Path('summary/analysis')
RUN = BASE / 'cyp27_v1_66213724'
MAIN = BASE / 'primary_refit_main_66197922'
SUB = BASE / 'primary_refit_subsample_66197944'
BUNDLE = BASE / 'cyp27_bundle_65958480_01/cyp27_v1.zip'
OLD = BASE / 'cyp_manu_65958480_01/sets.csv'
CONTEXT = BASE / 'cyp_context_65958480_01/tissues.csv'
FOCUS = ['Thyroid', 'Adrenal Gland']
P, Q, S, B = ('chr19_15934939_G_A_b38_G', 'chr19_15935840_C_A_b38_C',
              'chr19_15917047_A_T_b38_A', 'chr19_15941423_C_T_b38_C')
KEY = ['tissue', 'prior', 'model']


def verify(root, expected, name='review.zip'):
    assert (root / 'COMPLETE').read_text().strip() == expected
    with zipfile.ZipFile(root / name) as z:
        assert z.testzip() is None and len(z.namelist()) == len(set(z.namelist()))
        for key in z.namelist():
            assert key.startswith(root.name + '/') and '..' not in Path(key).parts
            assert z.read(key) == (BASE / key).read_bytes(), key


def members(s):
    return frozenset(str(s).split(';'))


def groups(df):
    return {k: list(v.itertuples(index=False)) for k, v in df.groupby(KEY)}


def cs_key(rows):
    return sorted(tuple(sorted(members(r.members))) for r in rows)


def get_tables():
    verify(RUN, '66213724')
    verify(RUN, '66213724', 'focus.zip')
    verify(MAIN, 'main 66197922')
    d = {}
    for path in sorted((RUN / 'all').glob('*.csv')):
        frame = d[path.stem] = pd.read_csv(path)
        if 'tissue' in frame:
            frame = frame[frame.tissue.isin(FOCUS)].reset_index(drop=True)
        pd.testing.assert_frame_equal(frame, pd.read_csv(RUN / 'focus' / path.name),
                                      check_dtype=False, check_exact=True)
    hashes = d['inputs'].set_index('source').md5.to_dict()
    with zipfile.ZipFile(BUNDLE) as z:
        manifest = z.read('cyp27_v1/SHA256SUMS')
        assert md5(manifest).hexdigest() == hashes['release']
        for entry in manifest.decode().splitlines():
            digest, key = entry.split('  ', 1)
            assert sha256(z.read(key)).hexdigest() == digest
    older = pd.read_csv(MAIN / 'inputs.csv').set_index('source').md5
    for k, value in hashes.items():
        if k != 'release':
            assert older.get(k, older.get('CYP4F11 ' + k)) == value
    f, c, z, g, r = [d[x] for x in ('fits', 'components', 'filters', 'tags', 'reference')]
    assert len(f) == 256 and not f.duplicated(KEY).any() and len(c) == 332
    assert len(r) == 54 and not r.duplicated(KEY[:2]).any()
    assert (r.filter(regex='^replay_') == 0).all().all()
    assert (r.max_iter == 100).all() and (r.tol == 1e-4).all()
    assert len(g) == 4*len(f) and not g.duplicated(KEY + ['tag']).any()
    assert g.available.all() and g.groupby('tag').snp.nunique().max() == 1
    assert ((g.n0+g.n1+g.n2).to_numpy() == f.set_index(KEY).n.reindex(
        pd.MultiIndex.from_frame(g[KEY])).to_numpy()).all()
    assert c.hp.all() and (c.checked_purity > .5).all()
    assert (c.purity - c.checked_purity).abs().max() < 1e-10
    assert (f.loc[~f.converged, 'iterations'] == 100).all()
    assert len(z) == 4*len(f) and not z.duplicated(KEY + ['filter']).any()
    def filt(name):
        return z[z['filter'] == name].drop(columns='filter').set_index(KEY).sort_index()
    for check in ('checked_native', 'common_dosage'):
        pd.testing.assert_frame_equal(filt('native'), filt(check))
    for x in c.itertuples():
        ids = members(x.members)
        assert x.size == len(ids) and x.lead in ids
        assert (x.primary_tag, x.secondary_tag, x.partner) == (P in ids, S in ids, B in ids)
    full = f[f.model == 'full']
    assert len(full) == 54 and full.primary_free.all()
    assert not f[f.model.isin(['primary_fixed', 'all_fixed'])].primary_free.any()
    assert len(f[~f.converged]) == 94
    old = pd.read_csv(OLD)
    saved = old[old.model.isin(['npmle', 'unimodal'])]
    check = c[c.model == 'full'].merge(saved, left_on=['tissue','prior','cs'],
        right_on=['tissue','model','cs'], validate='1:1', suffixes=('', '_old'))
    assert len(check) == len(saved) == 66
    assert (check.lead == check.lead_snp).all() and (check.pip-check.lead_pip).abs().max() < 1e-10
    assert (check.purity-check.purity_old).abs().max() < 1e-10
    assert all(members(x.members) == members(x.members_old) for x in check.itertuples())
    return d


def compare_main(f, c):
    old = pd.read_csv(MAIN / 'fits.csv').query("gene == 'CYP4F11'")
    cs = pd.read_csv(MAIN / 'components.csv').query("gene == 'CYP4F11' and hp")
    m = f.merge(old, on=KEY, suffixes=('', '_main'), validate='1:1')
    # The older primary mask includes *every* member of the original primary CS.
    mask = (m.tissue == 'Small Intestine') & m.model.isin(
        ['primary_fixed','primary_only','primary_ld_fixed'])
    assert len(m) == 88 and mask.sum() == 6
    m['same_mask'] = ~mask
    sets, prior_sets = groups(c), groups(cs)
    m['same_members'] = [cs_key(sets.get(t, [])) == cs_key(prior_sets.get(t, []))
                         for t in m[KEY].itertuples(index=False, name=None)]
    for k in ['primary_pip','secondary_pip','partner_pip','ell','elbo']:
        m[k+'_abs_diff'] = (m[k] - m[k+'_main']).abs()
        assert (m.loc[~mask, k+'_abs_diff'] < 1e-10).all()
    assert m.loc[~mask,'same_members'].all()
    assert (m.loc[~mask, 'n_cs'] == m.loc[~mask, 'n_main']).all()
    assert (m.n == m.n_donors).all() and (m.markers == m.n_snps).all()
    fields = KEY + ['same_mask','same_members','n_cs','n_main','primary_pip','primary_pip_main',
                    'secondary_pip','secondary_pip_main','partner_pip','partner_pip_main',
                    'ell_abs_diff','elbo_abs_diff']
    return m[fields], old[old.model == 'susie_1_0']


def summaries(d, standalone):
    f, c, r = [d[k] for k in ['fits','components','reference']]
    sets = groups(c)
    refs = r.set_index(KEY[:2])
    original = pd.read_csv(CONTEXT).set_index('tissue')
    rows, tissues = [], []
    for (t, prior), block in f.groupby(KEY[:2], sort=False):
        ff = block.set_index('model')
        tissue = dict(tissue=t, prior=prior, n=ff.n.iloc[0], susie_cs=original.at[t,'additive_retained'])
        assert ff.n.nunique() == 1 and tissue['n'] == original.at[t,'n']
        proxy = members(refs.at[(t,prior),'primary_ld'])
        assert P in proxy
        def sets_for(model):
            return sets.get((t, prior, model), [])
        full, fixed = sets_for('full'), sets_for('primary_fixed')
        x = [e for e in full if e.secondary_tag or e.partner]
        assert len(x) <= 1
        src = members(x[0].members) if x else set()
        tissue['membership_changed'] = cs_key(full) != cs_key(fixed)
        tissue['lead_changed'] = sorted(e.lead for e in full) != sorted(e.lead for e in fixed)
        tissue['lead_tie'] = any(e.tied for e in full + fixed)
        tissue['old_local_size'] = len(src)
        tissue['old_local_retained_any_cs'] = len(src & set().union(
            *(members(e.members) for e in fixed)))
        for m, fit in ff.iterrows():
            v = sets_for(m)
            assert len(v) == fit.n_cs
            tags = [e for e in v if e.secondary_tag or e.partner]
            assert len(tags) <= 1
            loc = tags[0] if tags else None
            top = [e for e in v if e.lead in proxy]
            assert len(top) <= 1
            pp = top[0] if top else None
            p_role = 'lead' if any(e.lead == P for e in v) else (
                'member' if any(e.primary_tag for e in v) else 'outside')
            if m in ('full', 'primary_fixed', 'primary_only', 'all_fixed'):
                pre = {'primary_fixed':'fixed', 'primary_only':'only', 'all_fixed':'additive'}.get(m, m)
                tissue.update({pre+'_'+k: value for k,value in dict(cs=len(v),
                    p_role=p_role, p_pip=fit.primary_pip, q_lead_pip=next((e.pip for e in v if e.lead == Q), None),
                    s_pip=fit.secondary_pip,
                    b_pip=fit.partner_pip, s_in=fit.s_tag, b_in=fit.partner_tag,
                    leads=';'.join(e.lead for e in v), sizes=';'.join(str(e.size) for e in v),
                    converged=fit.converged).items()})
            if t in FOCUS:
                assert not loc or (loc.lead == S and loc.partner and not loc.primary_tag)
                rows.append(dict(tissue=t,prior=prior,model=m,n=fit.n,cs=len(v),
                    p_pip=fit.primary_pip,p_role=p_role,ld_n=len(proxy),
                    p_or_ld_lead=pp.lead if pp else '',lead_pip=pp.pip if pp else None,
                    lead_delta=pp.lead_delta_mean if pp else None,lead_forced=pp.lead_delta_forced if pp else None,
                    s_pip=fit.secondary_pip,b_pip=fit.partner_pip,
                    s_size=loc.size if loc else None,overlap=loc.s_overlap if loc else None,
                    purity=fit.s_cs_purity,lbf=fit.s_cs_lbf,tag_alpha=fit.s_cs_tag_mass,
                    iterations=fit.iterations,converged=fit.converged,last_step=fit.last_step))
        tissues.append(tissue)
        if t in FOCUS:
            a = standalone[(standalone.tissue == t) & (standalone.prior == prior)].iloc[0]
            assert a.n == tissue['susie_cs'] and not a.secondary_tag
            rows.append(dict(tissue=t,prior=prior,model='susie_1_0',n=a.n_donors,cs=a.n,
                             p_pip=a.primary_pip,s_pip=a.secondary_pip,b_pip=a.partner_pip,
                             iterations=a.iterations,last_step=a.last_step))
    by = pd.DataFrame(tissues)
    assert (by.full_cs == by.fixed_cs).all() and (by.full_cs == by.only_cs).all()
    assert by.groupby('prior').membership_changed.sum().tolist() == [12,14]
    for _, v in by.groupby('prior'):
        assert len(v)==27 and (v.full_cs > 0).sum()==22
        assert v.full_cs.sum()==33 and v.additive_cs.sum()==29 and v.susie_cs.sum()==26
        switch = v[(v.full_p_role == 'lead') & (v.fixed_p_role != 'lead')]
        assert len(switch) == 5 and switch.fixed_leads.str.contains(Q).all()
    return by, pd.DataFrame(rows)


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('run_id', help='New output suffix, e.g. 66213724_01')
    options = arg.parse_args()
    if not re.fullmatch('[a-zA-Z0-9_-]+', options.run_id):
        arg.error('Use letters, digits, hyphens or underscores')
    out = BASE / ('cyp27_review_' + options.run_id)
    d = get_tables()
    recheck, standalone = compare_main(d['fits'], d['components'])
    tissues, focal = summaries(d, standalone)
    tables = dict(focal=focal, tissues=tissues, crosscheck=recheck)
    tsks = pd.read_csv(MAIN/'fits.csv').query("gene == 'TSKS'")
    check = pd.read_csv(MAIN/'contrasts.csv').query("gene == 'TSKS'")
    assert len(check) == 2 and check.strict_pattern.eq(True).all()
    tables['tsks'] = tsks[KEY + ['n_donors','n','primary_pip','secondary_pip','iterations','last_step']]
    inputs = [Path(__file__).resolve().relative_to(Path.cwd()), RUN/'review.zip', RUN/'focus.zip',
              BUNDLE, MAIN/'review.zip', OLD, CONTEXT]
    out.mkdir(exist_ok=False)
    for name, frame in tables.items():
        frame.to_csv(out / (name+'.csv'), index=False, lineterminator='\n')
    with (out/'SHA256SUMS').open('w', encoding='utf8', newline='\n') as handle:
        for path in inputs + sorted(out.glob('*.csv')):
            print(sha256(path.read_bytes()).hexdigest(), path.as_posix(), sep='  ', file=handle)
    print('Verified 54 replays, 66 archived sets, 256 fits, 82 matched constraints, '
          '6 intentional mask differences. Wrote', out)


if __name__ == '__main__':
    main()
