# Changed

## English

- `simcase`: **The factor entries in a CAD record's `measured.factors` are SuperLU's own count.** They are the `nnz` of scipy's `SuperLU` object, which includes the supernodal layout's padding and is read without copying the factor, rather than the nonzeros of L plus those of U.

## 한국어

- `simcase`: **CAD 기록의 `measured.factors`의 인자 항목 수는 SuperLU 자신이 센 수입니다.** L의 0 아닌 값 더하기 U의 0 아닌 값이 아니라, 초마디 배치의 채움을 포함하고 인자를 복사하지 않고 읽는 scipy `SuperLU` 객체의 `nnz`입니다.
