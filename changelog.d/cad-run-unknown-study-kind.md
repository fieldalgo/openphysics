# Fixed

## English

- Studio CAD: **a run or an estimate of a study that the document reader refuses answers with that refusal, not with a server error.** `POST /api/model3d/cad/runs` and `/estimate` gave HTTP 500 for a study with an unknown or missing `kind`, a `mesh` that is not an object, or a `heat` that names no study. They now answer as a replay of the document does, for example `CAD_SCHEMA` at `/studies/0/kind`. Studio does not write such documents; scripts can.

## 한국어

- Studio CAD: **문서 판독기가 거부하는 해석을 실행하거나 추정하면 서버 오류가 아니라 그 거부로 답합니다.** 해석의 `kind`가 없거나 모르는 값일 때, `mesh`가 객체가 아닐 때, `heat`가 없는 해석을 가리킬 때 `POST /api/model3d/cad/runs`와 `/estimate`가 HTTP 500을 냈습니다. 이제 문서를 다시 만들 때와 같게 답합니다(예: `/studies/0/kind`에서 `CAD_SCHEMA`). Studio는 이런 문서를 쓰지 않지만 스크립트는 쓸 수 있습니다.
