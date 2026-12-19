# Added

## English

- `simcase`: **`mechanics.contact3d` documents take a Coulomb friction coefficient and a load path.** `friction_coefficient` on the physics entry (every pair) or on a pair (overriding it) runs galerkin's `solve_frictional_contact_3d` along `load_factors` (default `[1]`): at each factor every load, prescribed displacement and rigid-surface translation is that multiple of the document's. The result is `mechanics.contact3d-friction-result-v1`, with the contact state, tangential traction and accumulated slip of every slave node. A document without a coefficient runs exactly as before (26 of 26 runs give the same arrays and summary); `load_factors` without friction stays refused. A block pressed and sheared on a rigid plane takes the exact uniform stick and slip states within 1.5e-13. [Contact documents](docs/packages/simcase/mechanics_contact3d.md#coulomb-friction).

## 한국어

- `simcase`: **`mechanics.contact3d` 문서가 Coulomb 마찰 계수와 하중 경로를 받습니다.** 물리 항목(모든 짝)이나 짝(덮어씀)의 `friction_coefficient`가 있으면 `load_factors`(기본 `[1]`)를 따라 galerkin의 `solve_frictional_contact_3d`로 풉니다: 하중계수마다 모든 하중, 지정 변위, 강체 면 이동이 문서 값의 그 배수입니다. 결과는 `mechanics.contact3d-friction-result-v1`이며 종속 절점마다 접촉 상태, 접선 견인력, 누적 미끄럼을 줍니다. 계수가 없는 문서는 전과 똑같이 실행됩니다(실행 26개 중 26개가 같은 배열과 요약). 마찰 없는 `load_factors`는 여전히 거부합니다. 강체 평면 위에서 눌리고 전단되는 블록이 정확한 균일 고착·미끄럼 상태를 1.5e-13 안에서 따릅니다. [접촉 문서](packages/simcase/mechanics_contact3d.md#coulomb-마찰).
