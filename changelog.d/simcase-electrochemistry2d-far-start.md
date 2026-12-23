# Changed

## English

- `simcase`: an electrochemistry document whose porous electrode starts far from its solution is refused with `E-SOLVE-STOPPED`, for example lithium-ion-like equilibrium potentials of 0.1 V and 3.9 V. Before, it raised the factorisation's bare `RuntimeError` ("Factor is exactly singular") to the caller. The engine starts the solid potential at 0 V. When a porous electrode starts more than 0.3 V from equilibrium, the refusal names it and its start overpotential, and gives a next step that keeps the solution: write its equilibrium potential as 0 V and lower its collector potential by the same amount. Converging results do not change.

## 한국어

- `simcase`: 다공 전극이 해에서 먼 곳에서 시작하는 전기화학 문서는 `E-SOLVE-STOPPED`로 거부됩니다. 리튬 이온과 비슷한 평형 전위 0.1 V와 3.9 V가 그 예입니다. 전에는 분해의 꾸밈없는 `RuntimeError`("Factor is exactly singular")가 호출한 쪽으로 올라갔습니다. 엔진은 고체 전위를 0 V에서 시작합니다. 다공 전극이 평형에서 0.3 V보다 멀리 시작하면 거부는 그 전극과 시작 과전압을 밝히고, 해를 그대로 두는 다음 단계를 줍니다: 그 평형 전위를 0 V로 쓰고 집전체 전위를 같은 만큼 낮추라는 것입니다. 수렴하는 결과는 바뀌지 않습니다.
