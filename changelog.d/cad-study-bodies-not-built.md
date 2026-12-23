# Changed

## English

- `simcase` Studio: **a structural or heat-structure study that lists its bodies (version 16 section 18) is refused for now** with `CAD_STUDY_BODIES` and `params` `{"reason": "not_built", "study"}`, before meshing, on the synchronous route and the job route. The readers accept the key, but the server does not yet solve on the listed bodies only; refusing such a study means no run solves the whole model as if the key were absent. A study without the key is unchanged.

## 한국어

- `simcase` Studio: **바디를 나열한 구조 또는 열-구조 연구(버전 16 18절)는 당분간 거부됩니다.** 동기 경로와 작업 경로 모두에서, 메시 전에 `CAD_STUDY_BODIES`와 `params` `{"reason": "not_built", "study"}`로 거부합니다. 읽기는 이 키를 받지만 서버는 아직 나열한 바디만으로 풀지 못합니다. 그런 연구를 거부하므로 어떤 실행도 키가 없는 것처럼 모델 전체를 풀지 않습니다. 키가 없는 연구는 그대로입니다.
