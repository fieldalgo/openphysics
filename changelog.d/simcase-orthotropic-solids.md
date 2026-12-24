# Added

## English

- `simcase`: **orthotropic materials in 3D stress documents.** `mechanics.elasticity3d` and `mechanics.thermoelastic3d` read a material's `orthotropic` record (three Young's moduli, Poisson ratios, shear moduli and expansion coefficients) and `physics.<name>.material_axes`, two perpendicular directions per region; isotropic materials may be mixed in. The summary lists the axes used and says that von Mises stress does not judge the failure of these materials. Criteria registered before the implementation: a held, heated box with turned axes to 1.1e-15, the warpage of a [0/90] laminate to 0.18 %, scikit-fem to 1.3e-14, identical bits with a direct `galerkin` call and for 42 existing documents. The other 3D kinds refuse the record by name. The Poisson ratios of an `orthotropic` record, plies of plates and shells included, are no longer refused at 0.5 and above when the moduli allow them. `physmat` registers `orthotropic_poisson_ratio` and the notice `I-DEFAULT-AXES`. [Page](docs/packages/simcase/mechanics_thermoelastic3d.md#orthotropic-materials).

## 한국어

- `simcase`: **3D 응력 문서의 직교이방성 재료.** `mechanics.elasticity3d`와 `mechanics.thermoelastic3d`가 재료의 `orthotropic` 기록(탄성계수, 푸아송 비, 전단 계수, 팽창 계수 셋씩)과 영역마다 서로 수직인 두 방향인 `physics.<name>.material_axes`를 읽습니다. 등방 재료와 섞어 쓸 수 있습니다. 요약은 사용한 축을 적고, von Mises 응력으로는 이 재료의 파손을 판단할 수 없음을 알립니다. 구현 전에 등록한 기준: 축을 돌린 고정·가열 상자 1.1e-15, [0/90] 적층의 휨 0.18 %, scikit-fem 1.3e-14, `galerkin` 직접 호출 및 기존 문서 42개와 비트 동일. 다른 3D 종류는 기록을 이름을 들어 거부합니다. 판·쉘의 층을 포함한 `orthotropic` 기록의 푸아송 비는 탄성계수가 허용하면 0.5 이상이어도 거부하지 않습니다. `physmat`에 `orthotropic_poisson_ratio`와 알림 `I-DEFAULT-AXES`를 등록했습니다. [문서](packages/simcase/mechanics_thermoelastic3d.md#직교이방성-재료).
