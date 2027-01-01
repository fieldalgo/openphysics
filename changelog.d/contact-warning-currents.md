# Added

## English

- simcase: the electroquasistatic documents (one frequency and in time, 2D and 3D), `flow.mhd_duct2d`, `thermal.mhd_duct2d` and the electrochemistry documents now also warn of conductors that meet along an edge or at a point only (`W-CONTACT-WITHOUT-AREA`), by the same judgement as the conduction documents. Two dielectrics count by σ − iωε, and the solid of porous electrodes apart from the electrolyte. The answers are unchanged. `flow.mhd2d`, whose currents miss such a contact the other way, is measured and documented, not told. See [what is looked at](docs/packages/simcase/contact_without_area_currents.md).

## 한국어

- simcase: 전기 준정적 문서(한 주파수와 시간, 2D와 3D), `flow.mhd_duct2d`, `thermal.mhd_duct2d`, 전기화학 문서도 변이나 점으로만 닿은 도체를 이제 경고합니다(`W-CONTACT-WITHOUT-AREA`). 판정은 전기전도 문서와 같습니다. 유전체는 σ − iωε로 보고, 다공 전극의 고체는 전해질과 따로 봅니다. 답은 바뀌지 않습니다. 그런 접촉에서 전류가 반대로 모자라는 `flow.mhd2d`는 재서 문서에 적었고 경고하지 않습니다. [무엇을 보는가](packages/simcase/contact_without_area_currents.md)를 보십시오.
