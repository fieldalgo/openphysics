# Added

## English

- `galerkin`: **thermal stress and natural frequencies on hexahedra.** `galerkin.hexahedra` gains `solve_thermoelasticity_hex_3d`, which takes nodal temperatures such as those of the hexahedral heat solve and expansion coefficients per region, and `solve_structural_modes_hex_3d`, with a consistent mass. Supports that leave a rigid motion are refused with the free translations and rotations named. The results of the existing solvers are unchanged. Registered before the code:
  - free, clamped and layered expansion to 1e-10 or better, and scikit-fem on the same discrete problems to 1e-10 (frequencies 1e-9);
  - 27-node cells converge on a warped laminate at orders of at least 2.99 (displacement) and 1.94 (stress), and its first frequency is within 2.1e-4;
  - 8-node displacements converge at orders of at least 1.86.

  **Registered, not met:** the 8-node stress order on warped laminates (0.82 to 0.88 against 0.9), the 8-node frequency of a warped plate 20 times as long as thick (7.6 % too high against 0.5 %), and the third axial mode of a rod (1.007 % against 1 % with 8 nodes, 4.0e-5 against 1e-5 with 27). Warped 8-node cells also leave a false stress in a free body under a linear temperature (up to 0.07 E α ΔT inside a cell); use 27-node cells there.

  [Thermal stress and natural frequencies](docs/packages/galerkin/hexahedra.md#thermal-stress-and-natural-frequencies).

## 한국어

- `galerkin`: **육면체에서 열응력과 고유진동수를 풉니다.** `galerkin.hexahedra`에 `solve_thermoelasticity_hex_3d`와 `solve_structural_modes_hex_3d`가 생겼습니다. 앞의 것은 육면체 열 풀이의 온도 같은 절점 온도와 영역별 열팽창 계수를 받고, 뒤의 것은 일관 질량을 씁니다. 지지가 강체 운동을 남기면 풀려 있는 이동과 회전을 이름으로 적어 거부합니다. 기존 솔버의 결과는 그대로입니다. 코드보다 먼저 등록한 기준대로:
  - 자유 팽창, 완전 구속, 층상 팽창이 1e-10 이내이고, 같은 이산 문제를 푼 scikit-fem과 1e-10(진동수 1e-9) 안에서 일치합니다;
  - 27절점 셀은 찌그러진 적층판에서 변위 차수 2.99 이상, 응력 차수 1.94 이상으로 수렴하고, 첫 진동수 오차가 2.1e-4 이내입니다;
  - 8절점 셀의 변위 차수는 1.86 이상입니다.

  **등록, 미충족:** 찌그러진 적층판에서 8절점의 응력 차수(0.82–0.88, 문턱 0.9), 길이가 두께의 20배인 찌그러진 판의 8절점 진동수(7.6 % 높음, 문턱 0.5 %), 막대의 셋째 축 방향 모드(8절점 1.007 %, 문턱 1 %; 27절점 4.0e-5, 문턱 1e-5)입니다. 찌그러진 8절점 셀은 선형 온도의 자유로운 물체에 가짜 응력도 남깁니다(셀 안쪽에서 최대 0.07 E α ΔT). 그런 곳에는 27절점을 쓰십시오.

  [열응력과 고유진동수](packages/galerkin/hexahedra.md#열응력과-고유진동수).
