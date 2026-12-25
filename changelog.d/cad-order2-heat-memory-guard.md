# Fixed

## English

- `simcase` Studio CAD: **a second-order steady heat whose iteration is not accepted is factored only when the factorization fits the memory limit.** The thermo-structural study's second-order heat asks galerkin's `before_factorization` the rule of section 15.4 for one unknown per node (`cad_fill.heat_check_p2`: the compact bound, then the referee). A factorization that does not fit is refused with `CAD_HEAT` `unsolved` and `{unknowns, factor_mb, limit_mb, preconditioner, element_order, factor_check}` before the structure, where it ran out of memory before; one that fits goes on to the same bits, and a heat the iteration solves is unchanged. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio CAD: **반복이 받아들여지지 않은 2차 정상 열은 인수분해가 메모리 한도에 들 때만 인수분해합니다.** 열-구조 연구의 2차 열은 galerkin의 `before_factorization`에 절점당 미지수 하나인 15.4절의 규칙(`cad_fill.heat_check_p2`: 압축 한계, 그다음 심판)을 묻습니다. 들지 않는 인수분해는 구조 전에 `CAD_HEAT` `unsolved`와 `{unknowns, factor_mb, limit_mb, preconditioner, element_order, factor_check}`로 거절하며, 전에는 이때 메모리가 모자랐습니다. 드는 인수분해는 같은 비트로 이어지고, 반복으로 풀리는 열은 그대로입니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
