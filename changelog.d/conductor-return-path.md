# Fixed

## English

- `galerkin`: **3D eddy-current solves refuse a current that has no way back.** A conductor between two flux walls, with every other face left at n × H = 0 and no other metal, can carry no net current. `solve_eddy_current_3d` gave such a post 7.8e8 Ω where its DC resistance is 2.5e-5 Ω, `solve_transient_eddy_current_3d` up to 1e16 V and `solve_circuit_eddy_current_3d` 8e7 V, without a word. The three now refuse it, name the conductor and say what to change: make a side that joins the two walls a flux wall, or model the return conductor. The simcase kinds built on them refuse such documents with the same reason. In a transient pair with opposite currents only the difference of the two voltages has a value; their common part, which was arbitrary, is now 0. [The way back of a conductor's current](docs/packages/galerkin/eddy_current_3d.md#the-way-back-of-a-conductors-current).

## 한국어

- `galerkin`: **3D 와전류 풀이가 돌아올 길이 없는 전류를 거부합니다.** 두 자속 벽 사이의 도체는 나머지 면이 모두 n × H = 0이고 다른 금속이 없으면 알짜 전류를 흘릴 수 없습니다. 직류 저항이 2.5e-5 Ω인 이런 기둥에 `solve_eddy_current_3d`는 7.8e8 Ω을, `solve_transient_eddy_current_3d`는 1e16 V까지, `solve_circuit_eddy_current_3d`는 8e7 V를 아무 말 없이 냈습니다. 이제 셋 모두 도체의 이름을 들어 거부하고 무엇을 바꾸면 되는지 말합니다. 두 벽을 잇는 옆면을 자속 벽으로 하거나, 돌아오는 도체를 모델에 넣으면 됩니다. 이 풀이를 쓰는 simcase 종류도 같은 까닭으로 그런 문서를 거부합니다. 과도 풀이에서 반대 전류를 준 한 쌍은 두 전압의 차이만 뜻이 있습니다. 임의의 값이던 공통 부분은 이제 0입니다. [도체의 전류가 돌아올 길](packages/galerkin/eddy_current_3d.md#도체의-전류가-돌아올-길).
