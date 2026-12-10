# Added

## English

- Tests: **stored quadrature of the Coulomb integral for an axially magnetised cylinder.** A record in `tests/refsol/reference_values/mpmath/` holds H (A/m) for a cylinder of radius and half-length 5 mm (B_r = 1.2 T) at 50 points inside and outside, integrated directly over the charged end discs in mpmath at 30 and 50 digits, with per-point error estimates and an independent tanh-sinh cross-check. A tracked generator beside it rebuilds the points and the record with the hash-pinned mpmath wheel. Its consumer checks the reference first and then `refsol.permanent_magnet_3d.cylinder` against it. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **축 방향 자화 원기둥의 쿨롱 적분 저장 구적값.** `tests/refsol/reference_values/mpmath/`의 레코드에 반지름과 반높이가 5 mm인 원기둥(B_r = 1.2 T)의 안팎 50점에서 H(A/m)를 담았습니다. 전하를 띤 두 끝면 위의 적분을 mpmath로 30자리와 50자리에서 직접 구했고, 점마다 오차 추정과 독립 tanh-sinh 교차 점검을 함께 저장했습니다. 옆의 추적되는 생성기가 해시 고정 mpmath 휠로 점과 레코드를 다시 만듭니다. 소비 시험은 참조를 먼저 확인한 뒤 `refsol.permanent_magnet_3d.cylinder`를 대조합니다. [저장된 기준값](stored-reference-values.md).
