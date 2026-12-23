# Fixed

## English

- `galerkin`: **the 3D transient eddy-current `solver="hx-pcg"` accepts a drive that passes through zero.** Each step solves for its increment with a floor scaled to the previous field, but the B acceptance divided by the new field, so a sine passing through zero or a field dropped to 1e-4 of itself was refused (a run failed at the step where the drive crossed zero). B is now accepted against the largest of the new field, the previous step's and the run's largest so far, so a source switched off and left off is accepted too (the accuracy is then relative to that largest field). The memory available to the fallback also reads the limits of the process's own cgroup and its ancestors (/proc/self/cgroup), not only the root's; `fallback="raise"` or `"direct"` with the direct solver is refused; a breakdown of the iteration is named as such; the page states the cost per step, the attainable B acceptance, the gauge in the air and the accuracy of weak conductors. [3D transient eddy currents](docs/packages/galerkin/transient_eddy_current_3d.md#iterative-solve-hx-pcg).

## 한국어

- `galerkin`: **3D 과도 와전류의 `solver="hx-pcg"`가 0을 지나는 구동을 받아들입니다.** 걸음마다 이전 장으로 정한 하한과 함께 증분을 푸는데, B 수락은 새 장으로 나눴기 때문에 0을 지나는 사인이나 1e-4로 떨어진 장이 거부되었습니다(구동이 0을 지나는 걸음에서 실행이 실패). 이제 B를 새 장, 이전 걸음 장, 지금까지 실행의 가장 큰 장 중 가장 큰 것에 대해 받아들이므로, 꺼진 채로 있는 원천도 받아들입니다(정확도는 그 가장 큰 장에 대한 것). 대체의 가용 메모리는 루트만이 아니라 프로세스 자신의 cgroup과 그 조상들의 한도(/proc/self/cgroup)도 읽습니다. 직접 풀이에 `fallback="raise"`나 `"direct"`를 주면 거부합니다. 반복의 붕괴를 붕괴라고 적습니다. 페이지에 걸음당 비용, 닿을 수 있는 B 수락, 공기 속 게이지, 약한 도체의 정확도를 적었습니다. [3D 과도 와전류](packages/galerkin/transient_eddy_current_3d.md#반복-풀이-hx-pcg).
