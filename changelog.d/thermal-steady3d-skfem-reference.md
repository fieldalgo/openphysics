# Added

## English

- `simcase`: **an independent scikit-fem reference for `thermal.steady3d` on the two Studio 3D heat cards.** On the same mesh, scikit-fem P1 matches our nodal temperatures and fixed-temperature heat rates within 2.4e-12 (gate 1e-9) on both cards. On card 1, "Via in a layer stack", a converged scikit-fem P2 reference on its own mesh passes its self-check (1.9e-3, gate 2e-3), and the heat balance (4 W within 1.5e-13) and 1D Voigt/Reuss bounds hold. The registered gap gates were not met: card 1's meshes at 40, 20 and 10 µm put one or two tetrahedron layers through the 10 µm oxide. The default 40 µm mesh under-predicts the Tmax rise by about 8 % (about 2.5 % at 7 µm); refining the oxide and via alone to 1.7 µm still leaves 1.2 %, because the Si next to the via stays at 40 µm. Both are now documented limitations. [3D steady heat](docs/packages/simcase/thermal_steady3d.md#independent-reference-scikit-fem-on-the-studio-3d-cards).

## 한국어

- `simcase`: **Studio 3D 열 카드 둘에서 `thermal.steady3d`를 독립 scikit-fem 참조와 비교합니다.** 같은 메시 위 scikit-fem P1은 두 카드 모두에서 우리 노드 온도와 고정 온도 열전달률과 2.4e-12 안으로 일치합니다(기준 1e-9). 카드 1 "Via in a layer stack"에서 자체 메시 위 수렴한 scikit-fem P2 참조는 자체 확인을 통과하고(1.9e-3, 기준 2e-3), 열 균형(4 W, 1.5e-13 안)과 1D Voigt/Reuss 한계도 성립합니다. 등록한 차이 기준은 충족하지 못했습니다. 카드 1의 40, 20, 10 µm 메시는 10 µm 산화막을 사면체 한두 층으로 지납니다. 기본 40 µm 메시는 Tmax 상승을 약 8 % 낮게 예측하며(7 µm에서 약 2.5 %), 산화막과 비아만 1.7 µm로 줄여도 비아 옆 Si가 40 µm로 남아 1.2 %가 남습니다. 둘 다 한계로 문서화했습니다. [3D 정상 열](packages/simcase/thermal_steady3d.md#독립-참조-studio-3d-카드의-scikit-fem-비교).
