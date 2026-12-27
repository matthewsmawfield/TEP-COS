from pathlib import Path
import importlib.util
import sys
import numpy as np
import pytest
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts/steps'))
def load(stem):
    spec = importlib.util.spec_from_file_location(stem, ROOT / 'scripts/steps' / (stem + '.py'))
    module = importlib.util.module_from_spec(spec)
    sys.modules[stem] = module
    spec.loader.exec_module(module)
    return module

b = load('step_02_pulsar_population_controls')
h = load('step_06_hybrid_maximum_analysis')

def test_mixed_whitespace_rotational_columns():
    text = 'M15 (NGC 7078)\n B2127+11C 0.33528\t30.52929\t4.99\t67.3\n'
    rows = b._parse_freire_gcpsr(text)
    assert rows[0]['name'] == 'B2127+11C'
    assert rows[0]['P_ms'] == pytest.approx(30.52929)
    assert rows[0]['P0_s'] > .030

def test_association_tags_do_not_match_reference_numbers():
    assert not b._looks_like_gc_assoc('SNR:G104.7+2.8[abc]', {'104'})
    assert not b._looks_like_gc_assoc('GRS:4FGL_J0610.2-2100[egc+13]', set())
    assert b._looks_like_gc_assoc('GRS:abc,GC:NGC104[ref]', set())
    assert b._looks_like_gc_assoc('EXGAL:LMC[ref]', set())
    assert b._is_freire_alias({'name':'J0000+0000','PSRB':'B0000+00'}, {'B0000+00'})

def test_period_matching_recovers_injected_shift():
    field = [dict(logP=-3+i/100, logPdot_abs=-20+i/50, log_b_proxy=-12+i/50) for i in range(40)]
    gc = [dict(r) for r in field[:20]]
    original = h.match_bootstrap(gc,field,n_boot=50)
    injected = [dict(r,logPdot_abs=r['logPdot_abs']+.6,log_b_proxy=r['log_b_proxy']+.3) for r in gc]
    result = h.match_bootstrap(injected,field,n_boot=50)
    assert result['diff_mean'] - original['diff_mean'] == pytest.approx(.6)
    assert result['matching_covariates'] == ['logP']

def test_frozen_control_sample_has_no_structured_contamination():
    atnf = h.parse_atnf_db()
    freire_names = set(__import__('re').findall(r'^\s*([JB]\S+)',h.FREIRE_TXT.read_text(),__import__('re').M))
    rows = h.get_additional_field_msps(atnf,set(),freire_names)
    assert len(rows) == 347
    assert all(not b._looks_like_gc_assoc(r['assoc'],set()) for r in rows)
    assert 'J0610-2100' in {r['name'] for r in rows}


def test_step37b_enclosed_mass_normalizations_json():
    import json
    p = ROOT / 'results' / 'outputs' / 'step_37b_cmc_enclosed_mass_normalizations.json'
    assert p.exists(), "step_37b_cmc_enclosed_mass_normalizations.json must exist"
    d = json.loads(p.read_text(encoding='utf-8'))
    assert d['n_clusters'] == 20
    assert d['n_unique_realizations'] == 14
    norms = d['normalizations']
    assert norms['plummer_at_rc_step37']['mean_excess_dex'] == pytest.approx(1.9317, abs=0.01)
    assert norms['nbody_snapshot_mass_shape_rescaled']['mean_excess_dex'] == pytest.approx(0.948, abs=0.01)
    assert norms['nbody_snapshot_mass_shape_rescaled']['ols_slope_vs_log_rho_c'] == pytest.approx(0.490, abs=0.01)
    assert norms['unscaled_native_cmc_snapshot']['mean_excess_dex'] == pytest.approx(0.465, abs=0.01)
    assert norms['harris_king_core_density_ml2']['mean_excess_dex'] == pytest.approx(0.259, abs=0.01)
    assert norms['harris_king_core_density_ml2']['sigma_vs_observed'] == pytest.approx(-3.70, abs=0.05)
