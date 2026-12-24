# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Keep introductory document code and independent physical controls reproducible."""
from pathlib import Path
import contextlib
import io
import json
import re
import runpy
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
PAGES = [
    *[f'packages/galerkin/{name}_tutorial.md' for name in
      ('thermal', 'joule', 'thermoelastic', 'transient', 'temperature_joule',
       'conjugate_heat',
       'induction_heating',
       'topology_optimization',
       'rotating_machine',
       'acoustics3d',
       'phase_change',
       'contact2d',
       'electrostatics',
       'transient_navier_stokes',
       'hyperelasticity3d',
       'prestressed_modes3d',
       'rotating_modes3d',
       'electrostatic_actuation',
       'ray_tracing')],
    'packages/simcase/layered_wall_tutorial.md',
    'packages/simcase/thermal_steady3d_tutorial.md', 'packages/simcase/mechanics_elasticity3d_tutorial.md',
    'packages/simcase/thermal_transient3d_tutorial.md', 'packages/simcase/mechanics_thermoelastic3d_tutorial.md',
    'packages/simcase/mechanics_modes3d_tutorial.md', 'packages/simcase/joule3d_tutorial.md',
    'packages/simcase/moisture3d_tutorial.md', 'packages/simcase/homogenization_tutorial.md',
    'guide/warnings.md',
    'packages/simcase/em_eddy_current_tutorial.md', 'packages/simcase/em_electroquasistatic_tutorial.md',
    'modeling/boundaries-units.md', 'results/saved-results.md',
    'validation/convergence.md', 'guide/troubleshooting.md',
    'modeling/materials.md', 'guide/execution-paths.md', 'results/waveguide-modes.md',
    'validation/slab-tutorial.md', 'results/thermoelastic-controls.md', 'results/run-records.md',
    'packages/simcase/cad_coupled_studies.md', 'packages/galerkin/unit_cell_tutorial.md',
]


@pytest.mark.parametrize('page', PAGES)
def test_bilingual_worked_code_and_outputs_match(page):
    def blocks(path):
        return re.findall(r'^```(?:python|sh|bash|text|json)\n(.*?)^```',
                          path.read_text(encoding='utf-8'), re.M | re.S)
    assert blocks(ROOT / 'docs' / page) == blocks(ROOT / 'docs/locales/ko/pages' / page)


def test_first_heat_examples_match_independent_uniform_references():
    heat = runpy.run_path(str(ROOT / 'examples/galerkin/thermal_steady2d.py'))
    x = heat['mesh'].nodes[:, 0]
    np.testing.assert_allclose(heat['result'].temperature, 350. - 25. * x, rtol=0, atol=1e-10)
    np.testing.assert_allclose(heat['result'].heat_flux[:, 0], 300., rtol=0, atol=1e-8)
    joule = runpy.run_path(str(ROOT / 'examples/galerkin/joule_heating.py'))['result']
    assert joule.thermal.temperature.max() == pytest.approx(300.3, abs=1e-8, rel=0)
    assert joule.generated_heat_rate_per_depth == pytest.approx(6., abs=1e-8, rel=0)
    transient = runpy.run_path(str(ROOT / 'examples/galerkin/transient_heat_uniform.py'))['result']
    expected = np.broadcast_to(300. + 2. * transient.time[:, None], transient.temperature.shape)
    np.testing.assert_allclose(transient.temperature, expected, rtol=0, atol=1e-10)
    np.testing.assert_allclose(transient.stored_heat_per_depth - transient.stored_heat_per_depth[0],
                               8. * transient.time, rtol=0, atol=1e-10)


@pytest.mark.parametrize('size', [4., 2.])
def test_layered_wall_saved_fields_match_series_resistance(tmp_path, monkeypatch, size):
    output = tmp_path / 'wall'
    script = ROOT / 'examples/simcase/layered_wall.py'
    monkeypatch.setattr(sys, 'argv', [str(script), str(output), '--mesh-size-mm', str(size)])
    runpy.run_path(str(script), run_name='__main__')
    q = 50. / (.01 / 10. + .03 / 1. + 1. / 50.)
    with np.load(output / 'fields.npz', allow_pickle=False) as fields:
        x = fields['node_coordinates'][:, 0]
        expected = 350. - q * (np.minimum(x, .01) / 10. + np.maximum(x - .01, 0.))
        np.testing.assert_allclose(fields['temperature'], expected, rtol=0, atol=1e-9)
        np.testing.assert_allclose(fields['heat_flux'][:, 0], q, rtol=1e-9, atol=1e-8)
        np.testing.assert_allclose(fields['heat_flux'][:, 1], 0., rtol=0, atol=1e-8)
        assert fields['reaction_heat_rate_per_depth'].sum() == pytest.approx(q * .01, rel=1e-9)
        assert fields['outward_convective_heat_rate_per_depth'].sum() == pytest.approx(q * .01, rel=1e-9)
    summary = json.loads((output / 'summary.json').read_text(encoding='utf-8'))
    assert summary['regions']['left_layer']['material'] == 'high_k'
    assert summary['regions']['background']['material'] == 'low_k'


def test_saved_result_document_blocks_preserve_exported_fields(tmp_path, monkeypatch):
    meshio = pytest.importorskip('meshio')
    script = ROOT / 'examples/simcase/layered_wall.py'
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', [str(script), 'out/wall-base', '--export'])
    runpy.run_path(str(script), run_name='__main__')
    text = (ROOT / 'docs/results/saved-results.md').read_text(encoding='utf-8')
    namespace = {}
    for code in re.findall(r'^```python\n(.*?)^```', text, re.M | re.S):
        exec(compile(code, 'docs/results/saved-results.md', 'exec'), namespace)
    folder = tmp_path / 'out/wall-base'
    with np.load(folder / 'fields.npz', allow_pickle=False) as fields:
        for name in ('view.vtu', 'second-view.vtu'):
            viewed = meshio.read(folder / name)
            np.testing.assert_array_equal(viewed.points[:, :2], fields['node_coordinates'])
            np.testing.assert_array_equal(viewed.point_data['temperature'], fields['temperature'])
            np.testing.assert_array_equal(viewed.cell_data['triangle_regions'][0], fields['triangle_regions'])
            np.testing.assert_array_equal(viewed.cell_data['heat_flux'][0][:, :2], fields['heat_flux'])


def test_material_selection_document_checks_source_and_range():
    import physmat
    namespace = _execute_document_python('modeling/materials.md')
    si = namespace['si']
    assert namespace['thermal_conductivity'] == 148.0
    assert si.properties['thermal_conductivity'].source
    assert si.source
    assert si.property('thermal_conductivity', temperature=400.0) == namespace['thermal_conductivity']
    assert namespace['vacuum_wavelength'] == 1.55e-6 and si.valid_vacuum_wavelength == (1.357e-6, 1.104e-5)
    with pytest.raises(physmat.OutOfRange):
        si.refractive_index(vacuum_wavelength=5e-7)
    with pytest.raises(TypeError):
        si.refractive_index(vacuum_wavelength='1550 nm')


def test_waveguide_interpretation_document_has_passive_loss():
    # exp(-i omega t): passive attenuation is Im n_eff > 0 and a positive loss in dB/m
    namespace = _execute_document_python('results/waveguide-modes.md')
    assert np.all(np.isfinite(namespace['effective_index']))
    assert np.all(namespace['effective_index'].imag > 0)
    assert np.all(np.asarray(namespace['loss_db_m']) > 0)


def _execute_document_python(page):
    text = (ROOT / 'docs' / page).read_text(encoding='utf-8')
    namespace = {}
    for code in re.findall(r'^```python\n(.*?)^```', text, re.M | re.S):
        exec(compile(code, page, 'exec'), namespace)
    return namespace


def test_slab_tutorial_separates_mesh_and_window_errors():
    example = runpy.run_path(str(ROOT / 'examples/galerkin/slab_convergence.py'))
    reference, rows = example['main']()
    assert reference == pytest.approx(2.851738987, abs=5e-10)
    mesh_errors = [row[4] for row in rows if row[0] == 'mesh']
    assert all(3.5 < a / b < 4.5 for a, b in zip(mesh_errors, mesh_errors[1:]))
    window_errors = [row[4] for row in rows if row[0] == 'window']
    assert window_errors[0] > 100 * window_errors[-1]
    assert window_errors[-1] < 1e-4


def test_thermoelastic_controls_match_uniform_3d_reductions():
    example = runpy.run_path(str(ROOT / 'examples/galerkin/thermoelastic_controls.py'))
    mesh, results = example['main']()
    a, young, nu = 12e-6 * 20, 70e9, .3
    for name, factor, inplane, zz, energy in (
        ('free_plane_stress', a, 0., 0., 0.),
        ('free_plane_strain', (1 + nu) * a, 0., -young * a, .5 * young * a*a),
        ('blocked_plane_strain', 0., -young*a/(1-2*nu),
         -young*a/(1-2*nu), 1.5*young*a*a/(1-2*nu)),
    ):
        r = results[name]
        np.testing.assert_allclose(r.displacement, factor * mesh.nodes, atol=1e-14, rtol=0)
        np.testing.assert_allclose(r.stress[:, :2], inplane, atol=1e-5, rtol=0)
        np.testing.assert_allclose(r.stress[:, 2], 0., atol=1e-5, rtol=0)
        np.testing.assert_allclose(r.stress_zz, zz, atol=1e-5, rtol=0)
        assert r.strain_energy_per_depth == pytest.approx(energy, abs=1e-8, rel=1e-12)
        np.testing.assert_allclose(r.reaction_force_per_depth.sum(axis=0), 0., atol=1e-5, rtol=0)
        moment = np.sum(mesh.nodes[:, 0]*r.reaction_force_per_depth[:, 1] - mesh.nodes[:, 1]*r.reaction_force_per_depth[:, 0])
        assert abs(moment) < 1e-5
    assert np.linalg.norm(results['blocked_plane_strain'].reaction_force_per_depth) > 1e6


def test_run_record_preserves_inputs_and_detects_changed_output(tmp_path, monkeypatch):
    script = ROOT / 'examples/simcase/record_wall_run.py'
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', [str(script), 'out/wall-recorded'])
    runpy.run_path(str(script), run_name='__main__')
    folder = tmp_path / 'out/wall-recorded'
    assert (folder / 'input.json').read_bytes() == (script.parent / 'layered_wall.json').read_bytes()
    record = json.loads((folder / 'run-record.json').read_text())
    assert record['convergence'] == 'not_checked'
    assert record['package_versions']['simcase']
    assert 'run-record.json' not in record['sha256']
    _execute_document_python('results/run-records.md')
    with (folder / 'summary.json').open('a') as stream:
        stream.write('\n')
    with pytest.raises(ValueError, match='Changed result file: summary.json'):
        _execute_document_python('results/run-records.md')


def test_coupled_studies_page_prints_its_outputs_and_matches_closed_forms():
    # each Python block of the page prints exactly the text block that follows it
    page = 'packages/simcase/cad_coupled_studies.md'
    text = (ROOT / 'docs' / page).read_text(encoding='utf-8')
    pairs = re.findall(r'^```python\n(.*?)^```\n\n```text\n(.*?)^```', text, re.M | re.S)
    assert len(pairs) == 3
    namespace = {}
    for code, expected in pairs:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            exec(compile(code, page, 'exec'), namespace)
        assert out.getvalue() == expected
    # the table: linear between its points, refused outside it
    assert namespace['conductivity'](425.0) == pytest.approx(5e4 + 3.5e5 * 175. / 350., rel=1e-15)
    with pytest.raises(ValueError):
        namespace['conductivity'](249.0)
    # the thermal strain of a linear coefficient: (alpha(t_ref) + alpha(t)) / 2 times the rise
    alpha = lambda t: 2.2e-6 + 1.2e-6 * (t - 250.) / 250.
    assert namespace['thermal_strain'](293.15, 400.) == pytest.approx((alpha(293.15) + alpha(400.)) / 2 * 106.85, rel=1e-13)
    assert namespace['thermal_strain'](400., 293.15) == pytest.approx(-namespace['thermal_strain'](293.15, 400.), rel=1e-15)
    # case R8 of the contract: rho c_eps 2e6, delta 0.5, the free factor -0.9
    rho_c_eps, uniaxial, free = namespace['factors'](1e9, .25, 1e-3, 300., 3.8e6)
    assert (rho_c_eps, uniaxial, free) == (pytest.approx(2e6, rel=1e-12), pytest.approx(.5, rel=1e-12), pytest.approx(-.9, rel=1e-12))


def test_unit_cell_tutorial_prints_its_table_and_the_sheet_is_the_laminate(monkeypatch):
    example = runpy.run_path(str(ROOT / 'examples/galerkin/unit_cell_laminate.py'))
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        sheet, laminate, _pad, _spread = example['main']([])
    np.testing.assert_allclose(sheet, laminate, rtol=1e-10, atol=0)
    text = (ROOT / 'docs/packages/galerkin/unit_cell_tutorial.md').read_text(encoding='utf-8')
    assert re.search(r'^```text\n(.*?)^```', text, re.M | re.S).group(1) == out.getvalue()
    code, = re.findall(r'^```python\n(.*?)^```', text, re.M | re.S)
    monkeypatch.chdir(ROOT)
    monkeypatch.setattr(sys, 'path', list(sys.path))
    namespace = {}
    exec(compile(code, 'docs/packages/galerkin/unit_cell_tutorial.md', 'exec'), namespace)
    assert namespace['stiffness'].shape == (6, 6) and namespace['expansion'].shape == (6,)
