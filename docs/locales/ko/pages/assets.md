# 포함된 이미지·fixture·데이터

[English](../../../assets.md) | **한국어**

이 목록은 포함된 비코드 자산을 저장소 이력과 생성 입력에 연결합니다. 아래 파일은
저장소에만 있고 패키지 sdist·wheel에는 들어가지 않습니다. 자체 그림,
화면 캡처와 fixture에는 저장소의 [Apache-2.0](../../../../LICENSE)가 적용되며,
별도로 명시한 자료는 [NOTICE](../../../../NOTICE)와 패키지 고지의 조건을 유지합니다.
과거 그림은 설명 자료이며 새 검증 실행의 결과가 아닙니다.

| 자산 | 출처와 재현 입력 |
|---|---|
| `examples/gmshio/hadley_rib_mesh.png` | `examples/gmshio/hadley_rib_mesh.py`의 예제 메시 그림 |
| `examples/meshine/compare_with_gmsh.png` | `examples/meshine/compare_with_gmsh.py`의 예제 메시 비교 |
| `examples/physmat/materials.png` | `examples/physmat/plot_materials.py`의 재료 함수 그래프. 광학 데이터는 `packages/physmat/NOTICE`의 조건을 유지함 |
| `docs/packages/simcase/geometry.png`, `mesh.png`, `results.png` | 자체 Studio의 이전 화면과 SOI-strip 예제 캡처. UI와 함께 커밋 `f44d7f8373f09ba9a7dbcd04066a0087485a3fd2`에 도입됐고 패키지 이름 변경 뒤에도 보존됨 |
| `examples/simcase/soi_strip_results.png` | 문서 실행기·입력과 함께 커밋 `07d4a89`에 도입한 SOI-strip 예제 그림. 벡터 예제에서 `python -m simcase run examples/simcase/soi_strip.json`으로 다시 만듦. 현재 그래프 생성 경로는 `packages/simcase/src/simcase/runner.py` |
| `docs/gallery/heated_plate.webp`, `heated_plate.png`, `coax.png`, `box_cavity.png` | `examples/simcase/gallery.py`가 `gallery_heated_plate.json`, `gallery_box_cavity.json`, 스크립트 안 동축 설정으로 그린 그림. 숫자와 버전은 [갤러리](gallery.md)에 있음. 판 재료값은 근사 예제 입력 |
| `docs/gallery/public_benchmarks.png` | `examples/galerkin/public_benchmarks.py`가 그린 그림(기본 메시, n = 1..16). 숫자·버전·기준은 [공개 벤치마크](packages/galerkin/public_benchmarks.md)에 있음. 층 상수는 근사 예제 입력 |
| `docs/gallery/chip_cooling_channel.png` | `examples/galerkin/chip_cooling_channel.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/conjugate_heat_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/induction_heated_rod.png` | `examples/galerkin/induction_heated_rod.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/induction_heating_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/cantilever_layout.png` | `examples/galerkin/cantilever_layout.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/topology_optimization_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/magnet_motor_torque.png` | `examples/galerkin/magnet_motor_torque.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/rotating_machine_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/muffler_transmission_loss.png` | `examples/galerkin/muffler_transmission_loss.py`가 그린 그림(기본 메시). 숫자는 [안내](packages/galerkin/acoustics3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/freezing_front.png` | `examples/galerkin/freezing_front.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/phase_change_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/roller_contact.png` | `examples/galerkin/roller_contact.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/contact2d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/coupled_traces.png` | `examples/galerkin/coupled_traces.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/electrostatics_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/shaft_spin_up.png` | `examples/galerkin/shaft_spin_up.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/transient_navier_stokes_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/soft_strip_bending.png` | `examples/galerkin/soft_strip_bending.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/hyperelasticity3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/busbar_losses.png` | `examples/simcase/busbar_losses.py`가 `eddy_current_busbar_pair.json`으로 그린 그림(기본 메시). 숫자는 [안내](packages/simcase/em_eddy_current_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/charging_insulation.png` | `examples/simcase/charging_insulation.py`가 `em_charging_two_layer_insulation.json`으로 그린 그림. 숫자는 [안내](packages/simcase/em_electroquasistatic_tutorial.md)에 있음. 재료값은 예제 입력 |
| `docs/gallery/unit_cell_laminate.png` | `examples/galerkin/unit_cell_laminate.py --cells 20`이 그린 그림(NumPy 2.5.5, SciPy 1.18.1, matplotlib 3.11.2). 숫자는 [단위 셀 튜토리얼](packages/galerkin/unit_cell_tutorial.md)에 있음. 재료 상수는 근사 예제 입력 |
| `docs/gallery/heated_strip_modes.png` | `examples/galerkin/heated_strip_modes.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/prestressed_modes3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/spinning_blade.png` | `examples/galerkin/spinning_blade.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/rotating_modes3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/beam_pull_in.png` | `examples/galerkin/beam_pull_in.py`가 그린 그림(기본 메시 중 가장 촘촘한 것). 숫자는 [안내](packages/galerkin/electrostatic_actuation_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/graded_rod_lens.png` | `examples/galerkin/graded_rod_lens.py`가 그린 그림(가장 짧은 간격). 숫자는 [안내](packages/galerkin/ray_tracing_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/chip_stack.png` | `examples/simcase/chip_stack.py`가 `thermal_chip_stack3d.json`으로 그린 그림. 숫자는 [안내](packages/simcase/thermal_steady3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/elastic_arm.png` | `examples/simcase/elastic_arm.py`가 `elastic_arm3d.json`으로 그린 그림. 숫자는 [안내](packages/simcase/mechanics_elasticity3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/chip_warmup.png` | `examples/simcase/chip_warmup.py`가 `thermal_chip_warmup3d.json`으로 그린 그림. 숫자는 [안내](packages/simcase/thermal_transient3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/bimetal_strip.png` | `examples/simcase/bimetal_strip.py`가 `thermoelastic_bimetal3d.json`으로 그린 그림. 숫자는 [안내](packages/simcase/mechanics_thermoelastic3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/arm_modes.png` | `examples/simcase/arm_modes.py`가 `modes_arm3d.json`으로 그린 그림. 숫자는 [안내](packages/simcase/mechanics_modes3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/current_strip.png` | `examples/simcase/current_strip.py`가 `joule_strip3d.json`과 `joule_strip_warmup3d.json`으로 그린 그림. 숫자는 [안내](packages/simcase/joule3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/damp_strip.png` | `examples/simcase/damp_strip.py`가 `moisture_compound3d.json`과 `hygrothermal_strip3d.json`으로 그린 그림. 숫자는 [안내](packages/simcase/moisture3d_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `docs/gallery/via_cell.png` | `examples/simcase/via_cell.py`가 `homogenization_copper_via3d.json`으로 그린 그림. 숫자는 [안내](packages/simcase/homogenization_tutorial.md)에 있음. 재료값은 근사 예제 입력 |
| `tests/gmshio/data/unit_square.geo`, `unit_square.msh` | reader·검사와 함께 커밋 `b2fe26a`에 도입한 단위 정사각형 형상과 메시 fixture. `.geo`에 점·변·physical tag를 명시함 |
| `tests/gmshio/data/meshine_utf8_names.msh` | meshine `write_msh`가 쓴 사면체 하나(영역 `공동`, 경계 `é`), UTF-8 365바이트. gmshio 시험이 meshine을 import하지 않도록 `tests/gmshio/test_gmshio_file_encoding.py`가 읽음 |

공개 검토에서 simcase 그림 네 개를 직접 열어 자체 UI·예제 내용과 대조했습니다.
그림의 예전 이름과 수치는 유지합니다. 이번 검토에서 그림을 byte 단위로 재생성하거나
메시 생성기를 다시 실행하지는 않았습니다. Git 작성자, 함께 도입된 이력과 해당
구현을 출처 근거로 기록합니다.

광학 테이블과 분산 계수의 출처는 `physmat._tables.REFERENCES`, 재료 source 문자열과
[physmat/NOTICE](../../../../packages/physmat/NOTICE)에 기록합니다. upstream
refractiveindex.info 데이터베이스는 CC0 1.0입니다. 출판된 benchmark 수치는
[galerkin-refsol/NOTICE](../../../../packages/galerkin-refsol/NOTICE)에 인용합니다.
handbook 값으로 표시된 대표 열·기계 상수는 근사 예제 입력입니다. 모든 값에 특정
handbook 판본을 명시한 것은 아니므로 인증된 측정값이나 RII 데이터로 표현하면 안 됩니다.

Gmsh는 별도로 설치하고 실행파일·파일 교환으로 호출합니다. 프로그램 라이선스와
수치 메시 출력은 구분합니다. 이 fixture나 이미지에 upstream solver 구현을 포함하지 않습니다.
