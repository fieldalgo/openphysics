# Changed

## English

- `galerkin`: **`solve_buoyant_flow_3d` refuses above 68,981 unknowns with `solver="direct"` and above 154,457 with `solver="gmres"` (were the interim 100,000 and 1,000,000).** As registered (G10), each limit is the largest side-heated cube at Ra 1e4 measured within 13 GiB and 60 minutes: n = 12 direct (6.1 GiB, 20 minutes; n = 16 predicted at about 22 GiB, not run) and n = 16 with GMRES (2.7 GiB, 11 minutes). At n = 20 (292,253 unknowns) the GMRES solve did not converge, its linear solves reaching the 1,000-iteration cap, after 113 minutes. A solve that was accepted between the new and the old limits is now refused with a message naming the limit. [Buoyant flow in 3D](docs/packages/galerkin/buoyant_flow3d.md#limits).

## 한국어

- `galerkin`: **`solve_buoyant_flow_3d`는 `solver="direct"`에서 미지수 68,981개, `solver="gmres"`에서 154,457개를 넘으면 거부합니다(전에는 임시 한도 100,000과 1,000,000).** 등록한 대로(G10) 각 한도는 13 GiB와 60분 안에서 측정한 Ra 1e4 옆면 가열 정육면체 가운데 가장 큰 것입니다: direct는 n = 12(6.1 GiB, 20분; n = 16은 약 22 GiB로 예측해 돌리지 않음), GMRES는 n = 16(2.7 GiB, 11분). n = 20(미지수 292,253개)에서 GMRES 풀이는 113분 뒤에도 수렴하지 않았습니다(선형 풀이가 반복 한도 1,000에 닿음). 새 한도와 옛 한도 사이에서 받아들여지던 풀이는 이제 한도를 밝히는 메시지와 함께 거부됩니다. [3D 부력 유동](packages/galerkin/buoyant_flow3d.md#한계).
