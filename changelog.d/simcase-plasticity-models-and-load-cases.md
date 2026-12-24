# Added

## English

- `simcase`, `physmat`: **`mechanics.plasticity3d` documents take Chaboche and Drucker–Prager plasticity, and a path for each load.** `model` chooses the law, for metals under cyclic load or for soil, rock and concrete; `load_cases` gives each load its own factors, such as a constant pressure under a cyclic displacement. Documents without these keys give the same bytes as before. Three examples: `plasticity_chaboche_cycle`, `plasticity_soil_triaxial`, `plasticity_load_cases`. Studio does not run them yet. [Plasticity documents](docs/packages/simcase/mechanics_plasticity3d.md#other-models-model).

## 한국어

- `simcase`, `physmat`: **`mechanics.plasticity3d` 문서가 Chaboche와 Drucker–Prager 소성, 하중마다 다른 경로를 받습니다.** `model`로 반복 하중을 받는 금속이나 흙·암석·콘크리트의 법칙을 고르고, `load_cases`로 하중마다 계수를 따로 줍니다. 예를 들어 압력은 그대로 두고 변위만 되풀이할 수 있습니다. 이 키가 없는 문서의 결과는 바이트까지 전과 같습니다. 예제는 `plasticity_chaboche_cycle`, `plasticity_soil_triaxial`, `plasticity_load_cases`입니다. Studio에서는 아직 실행하지 못합니다. [소성 문서](packages/simcase/mechanics_plasticity3d.md#다른-재료-모형-model).
