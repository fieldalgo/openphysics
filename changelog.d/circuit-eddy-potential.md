# Fixed

## English

- `galerkin`: **3D eddy currents on a circuit get the electric field of poor conductors right.** `solve_circuit_eddy_current_3d` left the vector potential inside a conductor to rounding when its conductivity, or the reciprocal of the step, was very small: on 1,500 random problems it was wrong by more than 0.1 % in about 30 and by more than 10 % in a few, and with it the electric field and the Joule power, without a word. This part is now checked by itself after every solve and solved for alone where needed. Of 336 of these problems that were refused, about 250 are now solved, and a solid conductor's current, off by a relative 8e-5 in the worst case, is right. A new `ConductorPotentialWarning` says when it cannot be resolved, and when rounding reaches the flux density or the sum of branches that nearly cancel. Runs that were sound are unchanged to the last bit. [Poor conductors and slow steps](docs/packages/galerkin/circuit_eddy_current_3d.md).

## 한국어

- `galerkin`: **회로에 연결한 3D 와전류가 전도율이 낮은 도체의 전기장을 바르게 구합니다.** `solve_circuit_eddy_current_3d`는 전도율이나 시간 간격의 역수가 아주 작으면 도체 안의 벡터 퍼텐셜을 반올림에 맡겼습니다. 무작위 문제 1,500개 가운데 약 30개에서 0.1 % 넘게, 몇 개에서는 10 % 넘게 틀렸고, 전기장과 줄 손실도 아무 말 없이 함께 틀렸습니다. 이제 풀이마다 이 성분을 따로 검사하고, 필요하면 이 성분만 따로 풉니다. 거부하던 336개 가운데 약 250개를 이제 풀며, 가장 나쁜 경우 상대 오차 8e-5까지 틀리던 도체의 전류도 맞습니다. 끝내 풀지 못하거나, 반올림이 자속밀도나 거의 상쇄되는 가지들의 합에 닿으면 새 `ConductorPotentialWarning`이 알립니다. 전에 맞던 계산은 마지막 비트까지 같습니다. [전도율이 낮은 도체와 긴 시간 간격](packages/galerkin/circuit_eddy_current_3d.md).
