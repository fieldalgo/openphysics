# Fixed

## English

- A `repair` of a closed solid that its import handed over for its tolerance tests (v16 section 4.4) now
  answers with the import's own `invalid` when the kernel finds nothing to repair. Before, the repair was
  kept with `"nothing": true`, and the body the import refused went on as if valid.

## 한국어

- 가져오기가 허용 오차 시험 때문에 넘긴 닫힌 솔리드(v16 4.4절)를 `repair`할 때, 커널이 고칠 것이 없다고
  하면 이제 가져오기 자신의 `invalid`로 답합니다. 전에는 repair가 `"nothing": true`로 남고, 가져오기가
  거부한 몸체가 유효한 것처럼 이어졌습니다.
