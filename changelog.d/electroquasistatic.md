# Added

## English

- `galerkin`: **electroquasistatics in 2D (planar, axisymmetric) and 3D**, conduction and polarization together. `galerkin.electroquasistatic` and `galerkin.electroquasistatic3d` give the potential, interface charge, delivered charge, loss and energy after a voltage step (two-stage SDIRK or backward Euler, any spacing of the instants), and the potential, loss and admittance matrix at one frequency. A floating metal beside an insulator keeps its accuracy at any ratio of conductivities: each connected group of strongly conducting cells has its common potential as an unknown, and every row of the system passes its own residual check. Fifteen criteria were registered before the code; one is not met (two concentric shells, axisymmetric, 1.091e-3 against 1e-3 on the finest registered mesh). A step that SDIRK2 would use to reverse the sign of a relaxing charge raises a `RuntimeWarning`. No magnetic induction, wave propagation or breakdown. `refsol.electroquasistatic` holds the closed forms.
- `physmat`: `initial_electric_potential` and `initial_free_charge_density` are registry names.

## 한국어

- `galerkin`: **2D(평면, 축대칭)와 3D 준정전 해석**, 전도와 분극을 함께 풉니다. `galerkin.electroquasistatic`과 `galerkin.electroquasistatic3d`가 전압 계단 뒤의 전위, 계면 전하, 나른 전하, 손실, 에너지(2단 SDIRK 또는 후진 Euler, 시간 간격은 자유)와 한 주파수의 전위, 손실, 어드미턴스 행렬을 줍니다. 절연체 옆에 떠 있는 금속도 전도도 비와 상관없이 정확도를 지킵니다. 전도성이 큰 셀이 이어진 덩어리마다 공통 전위를 미지수로 두고, 계의 모든 행을 따로 잔차 검사합니다. 코드보다 먼저 기준 열다섯을 등록했고 하나가 미충족입니다(축대칭 동심 껍질 둘, 등록한 가장 잔 메시에서 문턱 1e-3에 1.091e-3). SDIRK2가 이완하는 전하의 부호를 뒤집을 걸음에는 `RuntimeWarning`을 냅니다. 자기 유도, 파동 전파, 절연 파괴는 다루지 않습니다. 닫힌 꼴은 `refsol.electroquasistatic`에 있습니다.
- `physmat`: `initial_electric_potential`과 `initial_free_charge_density`가 등록부 이름이 됐습니다.
