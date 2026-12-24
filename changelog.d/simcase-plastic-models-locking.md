# Fixed

## English

- `galerkin`, `simcase`: **`W-P1-LOCKING` covers Chaboche and Drucker–Prager plasticity and load cases.** With the default linear tetrahedra a bent bar of either model came out with 7 to 78 % too much force. `estimate_plastic_locking` takes the properties of both models and `load_cases`; in documents a run where it cannot tell says so. J2 paths with one load factor are judged as before, bit for bit. The plasticity page also says how far few load factors are off, and that a repeated factor has no row in the result. [Method and limits](docs/packages/galerkin/plastic_locking.md#other-models-and-load-cases).

## 한국어

- `galerkin`, `simcase`: **`W-P1-LOCKING`이 Chaboche와 Drucker–Prager 소성, 하중 묶음까지 봅니다.** 기본값인 선형 사면체로 굽힌 막대가 두 모형에서 힘이 7~78 % 크게 나왔습니다. `estimate_plastic_locking`이 두 모형의 재료값과 `load_cases`를 받고, 문서에서는 가릴 수 없을 때 그렇다고 알립니다. 하중 계수가 하나인 J2 경로의 판단은 비트까지 전과 같습니다. 소성 쪽에는 계수가 적을 때 얼마나 틀리는지와, 되풀이한 계수는 결과에 행이 없다는 점도 적었습니다. [방법과 한계](packages/galerkin/plastic_locking.md#다른-모형과-하중-묶음).
