# Added

## English

- `simcase material`, `simcase.homogenized_material` and Studio's **From a periodic cell** give a laminate's conductivity as three values along the cell's axes, which `thermal.steady3d`, `thermal.transient3d` and `mechanics.thermoelastic3d` documents take. A cell that conducts alike in every direction gives one number. Added to a document of a type that reads one value, the material has none, and the reason is stated. [Use the result as a material](docs/packages/simcase/homogenization.md#use-the-result-as-a-material).

## 한국어

- `simcase material`, `simcase.homogenized_material`, Studio의 **주기 셀에서**가 층 적층의 열전도도를 셀의 축을 따른 값 셋으로 줍니다. `thermal.steady3d`, `thermal.transient3d`, `mechanics.thermoelastic3d` 문서가 그대로 받습니다. 모든 방향으로 같게 전도하는 셀은 숫자 하나를 줍니다. 값을 하나만 읽는 종류의 문서에는 열전도도를 뺀 재료를 넣고 이유를 알려 줍니다. [결과를 재료로 쓰기](packages/simcase/homogenization.md#결과를-재료로-쓰기).
