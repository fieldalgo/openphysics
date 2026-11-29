# Changed

## English

- Docs: the measured insulator ladder of `joule.transient3d`, re-measured after the galerkin heat-balance fix. The two-layer bar runs at conductivity ratios up to 1e21 (current to 1e-14). Its energy residual is 4.8e-13 at 1e-2 S/m, 1.3e-8 at 1e-5, 2.2e-4 at 1e-10 and 6.4e-2 at 1e-12, and reaches 1.0 from 1e-15 S/m. Below about 1e-11 S/m that ledger carries no information, and the run is not refused. The steady ratio limit is now "about 1e6". [Transient Joule heating in 3D](docs/packages/simcase/joule_transient3d.md#limits).

## 한국어

- 문서: galerkin 열 수지 수정 뒤 다시 측정한 `joule.transient3d`의 절연체 측정. 두 층 막대는 전도도 비 1e21까지 실행됩니다(전류 1e-14). 에너지 잔차는 1e-2 S/m에서 4.8e-13, 1e-5에서 1.3e-8, 1e-10에서 2.2e-4, 1e-12에서 6.4e-2이고, 1e-15 S/m부터 1.0에 이릅니다. 약 1e-11 S/m 아래에서는 그 수지가 아무 정보도 주지 않으며, 실행은 거부되지 않습니다. 정상 종류의 비 한계는 이제 "약 1e6"입니다. [3D 과도 Joule 가열](packages/simcase/joule_transient3d.md#한계).
