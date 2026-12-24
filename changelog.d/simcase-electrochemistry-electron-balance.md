# Fixed

## English

- `simcase`: **a forgotten electron number is warned about.** With `electrons` left at its default of 1 for Cu²⁺ (z = 2, ν = 1), a mole reacted carried half the charge, silently; in the steady deposition cell of the tests the current fell to 0.58 times. In the supporting-electrolyte mode, `W-ELECTRONS-MISMATCH` at the reaction's path now says when Σ z ν over the listed species differs from `electrons`. ν = 2 with n = 2 is the same fault from the other side. A reaction whose other ions are not listed is the honest exception, for `accept`. The page also says what the sign checks do not see: signs are checked only for species with an order, and through Σ z ν for charged ones, so a neutral product with the wrong sign is not seen. [2D electrochemistry](docs/packages/simcase/electrochemistry2d.md#physics-keys).

## 한국어

- `simcase`: **빠뜨린 전자 수에 경고를 냅니다.** Cu²⁺(z = 2, ν = 1)에서 `electrons`를 기본값 1로 두면, 반응한 1몰이 아무 말 없이 절반의 전하를 날랐습니다. 시험의 정상 석출 셀에서는 전류가 0.58배로 줄었습니다. 지지 전해질 모드에서 나열한 화학종에 대한 Σ z ν가 `electrons`와 다르면, 이제 반응의 경로에 `W-ELECTRONS-MISMATCH`를 냅니다. n = 2에 ν = 2로 쓴 것은 반대편에서 본 같은 잘못입니다. 다른 이온을 나열하지 않은 반응은 정당한 예외이며 `accept`로 받습니다. 문서에는 부호 검사가 보지 못하는 것도 적었습니다: 부호는 차수가 있는 화학종과, Σ z ν로 하전 화학종에 대해서만 검사하므로, 틀린 부호의 중성 생성물은 보이지 않습니다. [2D 전기화학](packages/simcase/electrochemistry2d.md#물리-키).
