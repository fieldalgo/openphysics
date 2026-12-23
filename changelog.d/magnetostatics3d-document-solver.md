# Added

## English

- `simcase`: **an `em.magnetostatics3d` document can ask for the iterative solve with `"solver": "hx-pcg"`.** A solenoid whose direct solve was ended by the system for lack of memory (500,194 free edges) takes 127 s and 1.6 GiB. Only the document chooses it; the summary gives the path taken, and a fall back to the direct solve is printed. It takes linear documents without magnets and needs `galerkin[amg]` ([large models](docs/packages/simcase/em_magnetic3d.md#large-models)).
- `simcase`: **a direct 3D magnetostatic solve expected to need more than 1.5 times the available memory is refused before it starts**, naming the iterative solver, instead of being ended by the system without an error; between 0.6 and 1.5 times a note is printed first. A container's memory limit counts.
- `galerkin`: `solve_magnetostatics_3d` and `inductance_matrix_3d` take `direct_fallback=False`, which refuses an `hx-pcg` iteration that is not accepted instead of factoring; `inductance_matrix_3d` takes `solver` ([details](docs/packages/galerkin/magnetostatics_3d.md)).

## 한국어

- `simcase`: **`em.magnetostatics3d` 문서가 `"solver": "hx-pcg"`로 반복 풀이를 고를 수 있습니다.** 직접 풀이로는 메모리 부족으로 시스템이 끝내던 솔레노이드(자유 모서리 500,194개)를 127초, 1.6 GiB로 풉니다. 문서에 적을 때만 쓰고, 요약에 실제로 간 길이 있으며, 직접 풀이로 돌아가면 출력으로 알립니다. 자석이 없는 선형 문서만 받고 `galerkin[amg]`가 필요합니다([큰 모델](packages/simcase/em_magnetic3d.md#큰-모델)).
- `simcase`: **쓸 수 있는 메모리의 1.5배가 넘게 필요할 것으로 보이는 3D 정자기 직접 풀이를 시작 전에 거부합니다.** 시스템이 오류 없이 끝내는 대신 반복 풀이를 알려 줍니다. 0.6배와 1.5배 사이면 알림을 먼저 냅니다. 컨테이너의 메모리 한도도 봅니다.
- `galerkin`: `solve_magnetostatics_3d`와 `inductance_matrix_3d`가 `direct_fallback=False`를 받아, 받아들여지지 않은 `hx-pcg` 반복을 분해하지 않고 거부합니다. `inductance_matrix_3d`는 `solver`도 받습니다([자세히](packages/galerkin/magnetostatics_3d.md)).
