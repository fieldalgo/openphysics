# Fixed

## English

- galerkin, simcase: **a steady species problem whose level nothing fixes is refused** instead of reporting convergence at about 1e14 mol/m^3. Before a steady solve, `galerkin.species_transport.undetermined_levels` names a species with no sink and a conserved combination that no boundary holds. A species has no sink when it has no prescribed concentration, no mass transfer with k_m > 0 and no consuming reaction; an advective outflow does not count (A → B with only A prescribed). A conserved combination is one like A + B in a closed A ⇌ B. After the solve, a balance closure above 1e-2 of the largest term is refused. `species.transport2d` applies the same rule before meshing, at `physics.<name>.species.<species>`. [Page](docs/packages/galerkin/species_transport.md#api).

## 한국어

- galerkin, simcase: **아무것도 수준을 정하지 않는 정상 화학종 문제를 거부합니다.** 전에는 약 1e14 mol/m^3에서 수렴했다고 보고했습니다. 정상 해석 전에 `galerkin.species_transport.undetermined_levels`가 빠져나갈 곳이 없는 화학종과, 어떤 경계도 붙잡지 않는 보존 조합의 이름을 댑니다. 지정 농도, k_m > 0인 물질 전달, 소비 반응이 모두 없으면(이류 유출은 세지 않습니다) 빠져나갈 곳이 없는 화학종입니다(A만 지정한 A → B). 보존 조합은 닫힌 A ⇌ B의 A + B 같은 것입니다. 해석 뒤에는 가장 큰 항의 1e-2를 넘는 수지 closure를 거부합니다. `species.transport2d`는 같은 규칙을 격자 전에 `physics.<이름>.species.<화학종>`에서 적용합니다. [문서](packages/galerkin/species_transport.md#api).
