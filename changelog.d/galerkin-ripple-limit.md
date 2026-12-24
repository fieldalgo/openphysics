# Changed

## English

- `galerkin`: **the stability limit of electrostatic actuation no longer depends on single elements.** For soft layers about as thick as their gap, the voltage at which the surface ripples was off by several percent on irregular meshes, to either side, and refining did not cure it. Ripples the mesh resolves are now counted and shorter ones judged from the local strain and field: for g = H 0.866 to 0.87145 of the voltage maximum on the meshes tried (exact 0.87145). `stability_limit_*` and `stable` change for such layers; the old value stays as `mesh_stability_limit_electric_potential`. Curves, voltage maxima and pull-in limits are identical. The search for the limit could also fail or stop 1e-5 off; it now steps from the last stable state. **Registered, not met:** a run was to take at most 10 % longer; beams take 3 to 11 %, a rippling layer 8 to 20 %. [Electrostatic actuation](docs/packages/galerkin/electrostatic_actuation.md).

## 한국어

- `galerkin`: **정전 구동의 안정 한계가 더는 요소 하나에 좌우되지 않습니다.** 간극과 두께가 비슷한 무른 층에서 표면 잔물결이 생기는 전압이 불규칙한 메시에서 위아래로 몇 퍼센트 틀렸고, 세분해도 낫지 않았습니다. 이제 메시가 푸는 잔물결은 세고, 더 짧은 것은 그 점의 변형률과 전기장으로 판정합니다. g = H이면 해 본 메시들에서 전압 최댓값의 0.866~0.87145배입니다(정확한 값 0.87145). 이런 층에서 `stability_limit_*`와 `stable`이 바뀌며, 예전 값은 `mesh_stability_limit_electric_potential`로 남습니다. 곡선, 전압 최댓값, 풀인 한계는 똑같습니다. 한계를 찾다가 실패하거나 1e-5만큼 어긋나던 것도 마지막 안정 상태에서 이어 찾도록 고쳤습니다. **등록, 미충족:** 실행 시간은 최대 10 % 늘어야 했지만 보는 3~11 %, 잔물결 층은 8~20 % 늘었습니다. [정전 구동](packages/galerkin/electrostatic_actuation.md).
