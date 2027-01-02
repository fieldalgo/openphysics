# Changed

## English

- `galerkin`: **the Spalart-Allmaras result reports `negative_working_variable_count` and `working_variable_min_over_nu`: ν̃ < 0 is the model's negative branch (μ_t = 0 there), which was not reported; on the flat plate at ν = 2e-9 there were 138 to 1,252 of them, down to −6079ν.** They are reported, not warned about. The computed arrays are bit-identical. [RANS](docs/packages/galerkin/rans.md#results).

## 한국어

- `galerkin`: **Spalart-Allmaras 결과가 `negative_working_variable_count`와 `working_variable_min_over_nu`를 보고합니다. ν̃ < 0은 모형의 음의 가지(그곳의 μ_t = 0)인데 그동안 보고되지 않았습니다. ν = 2e-9 평판에서 138–1,252개였고 가장 작은 값은 −6079ν였습니다.** 경고가 아니라 보고입니다. 계산한 배열은 비트까지 같습니다. [RANS](packages/galerkin/rans.md#결과).
