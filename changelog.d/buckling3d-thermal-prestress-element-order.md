# Added

## English

- `simcase`: **`mechanics.buckling3d` takes a thermal prestress and `element_order: 2`.** `stress_free_temperature` with the heat keys of `mechanics.thermoelastic3d` solves the steady heat on the same mesh first; the load factor then multiplies every mechanical load and the temperature rise together (the summary says so in `load_factor_scope`, and `fields.npz` adds `temperature`). `element_order: 2` solves on ten-node tetrahedra, which do not lock in bending: the example column at 5 mm is 0.32 % above the shear-corrected column where linear tetrahedra are 19.4 % above. Documents without these keys run as before, to the bit. Checked before implementation against the clamped–guided thermal column (−0.25 % and −0.61 % at `element_order: 2`), linearity in the rise, and scikit-fem 12.0.2's own heat, prestress and eigensolve on the same mesh (within 1.4e-10); the registered gates did not catch the mechanical loads being dropped beside a thermal prestress, and the post-hoc check that does is marked as such. [Linear buckling in 3D](docs/packages/simcase/mechanics_buckling3d.md#thermal-prestress).

## 한국어

- `simcase`: **`mechanics.buckling3d`가 열 예응력과 `element_order: 2`를 받습니다.** `stress_free_temperature`와 `mechanics.thermoelastic3d`의 열 키를 주면 같은 메시에서 정상 열을 먼저 풀고, 하중 배수는 모든 기계 하중과 온도 상승에 함께 곱해집니다(요약의 `load_factor_scope`가 밝히고, `fields.npz`에 `temperature`가 더해짐). `element_order: 2`는 굽힘에서 잠기지 않는 10절점 사면체에서 풉니다: 예제 기둥을 5 mm에서 풀면 전단 보정 기둥보다 0.32 % 높고, 선형 사면체는 19.4 % 높습니다. 이 키가 없는 문서는 비트까지 전과 같게 돕니다. 구현 전에 정한 기준으로 고정-안내 열 기둥(`element_order: 2`에서 −0.25 %, −0.61 %), 상승에 대한 선형성, 같은 메시에서 scikit-fem 12.0.2 자신의 열·예응력·고유 풀이(1.4e-10 안)와 비교했습니다. 열 예응력과 함께 기계 하중을 버리는 결함은 등록 판정이 잡지 못했고, 그것을 잡는 사후 검사는 사후로 표시했습니다. [3D 선형 좌굴](packages/simcase/mechanics_buckling3d.md#열-예응력).
