# Added

## English

- `simcase`: **moisture diffusion and swelling stress as documents.** `moisture.transient3d` solves how a 3D component takes up moisture; `mechanics.hygrothermal3d` adds the stress of the swelling at every stored time, alone or with a uniform temperature change, for isotropic and orthotropic materials. Materials that take up no moisture say `"impermeable": true`. `study.time.maximum_step` bounds the solver's time step apart from the stored times; without it a warning advises one from the diffusion time. Criteria registered before the implementation: uptake of two layers to 0.23 %, mass balance to 1.2e-16, the curvature of a swollen compound on copper to 0.002 %, scikit-fem to 2.1e-14, identical bits with a direct `galerkin` call. `physmat` places the three moisture properties in materials and registers the warning `W-STEP-UNBOUNDED`. [Page](docs/packages/simcase/moisture3d.md).

## 한국어

- `simcase`: **수분 확산과 팽윤 응력 문서.** `moisture.transient3d`는 3D 구성 요소가 수분을 흡수하는 과정을 풀고, `mechanics.hygrothermal3d`는 저장 시각마다 팽윤 응력을 단독으로 또는 균일한 온도 변화와 함께, 등방·직교이방성 재료에서 풉니다. 수분을 흡수하지 않는 재료에는 `"impermeable": true`를 적습니다. `study.time.maximum_step`은 저장 시각과 따로 풀이의 시간 간격을 제한하며, 없으면 확산 시간에서 얻은 간격을 경고로 권합니다. 구현 전에 등록한 기준: 두 층의 흡습 0.23 %, 질량 수지 1.2e-16, 구리 위 팽윤 봉지재의 곡률 0.002 %, scikit-fem 2.1e-14, `galerkin` 직접 호출과 비트 동일. `physmat`은 수분 물성 셋을 재료에 두고 경고 `W-STEP-UNBOUNDED`를 등록했습니다. [문서](packages/simcase/moisture3d.md).
