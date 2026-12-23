# Fixed

## English

- `simcase` Studio: **an order 2 structure the iteration does not solve after a memory stop is refused with words that are true.** The second solve after a memory stop iterates alone. If its iteration was not accepted, the refusal said "factoring it would need about N MB, over the limit" with the compact bound, which can lie under the limit there. It now says that the factorization was stopped at the memory limit and the iteration alone was not accepted. `factor_check` is `memory_stop` and `factor_mb` is the limit the factorization was stopped at; these are listed in the contract and on the support page. [CAD support](docs/packages/simcase/cad_support.md).

## 한국어

- `simcase` Studio: **메모리 멈춤 다음에 반복이 풀지 못한 2차 구조는 참인 말로 거부됩니다.** 메모리 멈춤 다음의 두 번째 풀이는 반복만으로 풉니다. 그 반복이 받아들여지지 않으면, 거부는 조밀 한계로 "factoring it would need about N MB, over the limit"이라고 말했는데, 그때 그 한계는 한도 아래일 수 있습니다. 이제 거부는 분해가 메모리 한도에서 멈췄고 반복만으로는 받아들여지지 않았다고 말합니다. `factor_check`는 `memory_stop`이고 `factor_mb`는 분해가 멈춘 한도이며, 둘 다 계약과 지원 페이지에 적었습니다. [CAD 지원](packages/simcase/cad_support.md).
