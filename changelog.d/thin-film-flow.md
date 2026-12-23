# Added

## English

- `galerkin.thin_film`: **thin-film flow by the Reynolds equation.** `solve_liquid_film` and `solve_transient_liquid_film` compute oil films with mass-conserving (JFO) or Swift–Stieber cavitation, `solve_gas_film` steady gas films with slip at small gaps, and `solve_squeeze_film` the spring and damping of the gas under a vibrating plate. They warn where the thin-film assumption fails. Registered before the code: the 28 rows of the Lund–Thomsen finite journal bearing tables are matched to 1.2 % in the Sommerfeld number and 2.4 % in side flow, the liquid balances to 1e-10 in ruptured films too, and Blech's series to 0.23 % up to squeeze number 100. **Registered, not met:** Blech's damping at squeeze number 1000 on a uniform mesh (up to 2.05 % against 0.5 %), and the front and centre pressure of opening and closing plates with 400 backward Euler steps (up to 7.7 % against 1 %). Eight new quantities in `physmat.units`. [Thin-film flow](docs/packages/galerkin/thin_film.md).

## 한국어

- `galerkin.thin_film`: **Reynolds 방정식의 얇은 막 유동.** `solve_liquid_film`과 `solve_transient_liquid_film`은 질량을 보존하는(JFO) 또는 Swift–Stieber 공동 조건의 기름 막을, `solve_gas_film`은 작은 간격에서 미끄럼이 있는 정상 기체 막을, `solve_squeeze_film`은 진동하는 판 아래 기체의 강성과 감쇠를 계산합니다. 얇은 막 가정이 깨지면 경고합니다. 코드보다 먼저 등록한 기준대로, Lund–Thomsen 유한 저널 베어링 표의 28행을 Sommerfeld 수 1.2 %, 측면 유량 2.4 % 안에서 맞추고, 끊어진 막에서도 액체 수지가 1e-10 안이며, 압착수 100까지 Blech 급수와 0.23 % 안에서 일치합니다. **등록, 미충족:** 균일 메시에서 압착수 1000의 Blech 감쇠(0.5 %에 대해 최대 2.05 %), 그리고 후진 Euler 400단계로 푼 열리고 닫히는 판의 경계와 중심 압력(1 %에 대해 최대 7.7 %). `physmat.units`에 물리량 여덟 개가 늘었습니다. [얇은 막 유동](packages/galerkin/thin_film.md).
