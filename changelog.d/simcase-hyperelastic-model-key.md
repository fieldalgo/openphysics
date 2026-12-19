# Added

## English

- `simcase`: **`mechanics.hyperelasticity3d` documents choose the hyperelastic law with `model`.** `{"type": "mooney_rivlin", "c01_fraction": r}` and `{"type": "ogden", "terms": [{"weight": m_p, "exponent": a_p}, ...]}` run galerkin's `solve_hyperelastic_3d` with `MooneyRivlin` or `Ogden`; `{"type": "neo_hookean"}` is the default law. A document without `model` runs exactly as before (26 of 26 runs give the same arrays and summary). Homogeneous stretch, traction and compression states match the Mooney–Rivlin and Ogden laws written in principal stretches within 8.3e-14 and 3.4e-13. [Hyperelastic documents](docs/packages/simcase/mechanics_hyperelasticity3d.md#model).

## 한국어

- `simcase`: **`mechanics.hyperelasticity3d` 문서가 `model`로 초탄성 법칙을 고릅니다.** `{"type": "mooney_rivlin", "c01_fraction": r}`와 `{"type": "ogden", "terms": [{"weight": m_p, "exponent": a_p}, ...]}`는 galerkin의 `solve_hyperelastic_3d`를 `MooneyRivlin`이나 `Ogden`으로 부르고, `{"type": "neo_hookean"}`은 기본 법칙입니다. `model`이 없는 문서는 전과 똑같이 실행됩니다(실행 26개 중 26개가 같은 배열과 요약). 균질한 늘임·견인·압축 상태가 주신장으로 적은 Mooney–Rivlin·Ogden 법칙과 8.3e-14, 3.4e-13 안에서 맞습니다. [초탄성 문서](packages/simcase/mechanics_hyperelasticity3d.md#모형).
