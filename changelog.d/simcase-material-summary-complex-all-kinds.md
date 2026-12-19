# Fixed

## English

- `simcase`: **the remaining summaries no longer fail on a complex material value.** The summaries of mechanics.plasticity3d, mechanics.hyperelasticity3d, mechanics.contact3d, mechanics.elasticity2d, mechanics.thermoelastic2d, thermal.steady2d, thermal.transient2d, joule.transient3d and mechanics.transient_thermoelastic3d (and multiphysics documents that contain them) raised `TypeError` when a material carried `relative_permittivity`, which the reader holds complex also when the run does not read it. Their `materials` now write such a value as a complex value object, as the other 3D kinds already did. Real values, table records and temperature models are written as before.

## 한국어

- `simcase`: **남은 요약도 복소수 재료 값에서 실패하지 않습니다.** mechanics.plasticity3d, mechanics.hyperelasticity3d, mechanics.contact3d, mechanics.elasticity2d, mechanics.thermoelastic2d, thermal.steady2d, thermal.transient2d, joule.transient3d, mechanics.transient_thermoelastic3d(와 이들을 담은 다중 물리 문서)의 요약은 재료에 `relative_permittivity`가 있으면 `TypeError`를 냈습니다. 리더는 실행이 그 값을 읽지 않을 때도 복소수로 담습니다. 이제 이들의 `materials`도 다른 3D 종류처럼 그런 값을 복소수 값 객체로 씁니다. 실수 값, 표 기록, 온도 모형은 전과 같이 씁니다.
