# Added

## English

- `simcase evidence <result folder | document>` and `simcase.result_evidence` show in one place how far a result can be trusted: what its type was checked against, the registered criteria that were missed or could not be settled, the warnings of the run with those the document accepts, the balances it saved, and the pages to read, in English or Korean. They cover `electric.steady3d`, `thermal.steady3d`, `joule.steady3d`, `mechanics.thermoelastic3d`, `mechanics.elasticity3d` and the 3D chain of a multiphysics document; another type is said to have no evidence data yet. Studio's 3D results have it as a closed line, "How far can I trust this answer?", and programs can ask `simcase.evidence_of_types`. Your own problem is not checked, and no saved file changes. The data are copied from the documentation by `tools/result_evidence.py`, and CI fails when the two differ. See [how far a result can be trusted](docs/results/evidence.md).

## 한국어

- `simcase evidence <결과 폴더 | 문서>`와 `simcase.result_evidence`가 결과를 어디까지 믿어도 되는지 한곳에 보여 줍니다. 그 종류를 무엇과 견주어 검사했는지, 등록했지만 못 맞췄거나 정하지 못한 기준, 이 실행의 경고와 문서가 받아들인 경고, 저장된 보존 잔차, 더 읽을 쪽을 영어나 한국어로 냅니다. `electric.steady3d`, `thermal.steady3d`, `joule.steady3d`, `mechanics.thermoelastic3d`, `mechanics.elasticity3d`와 다중물리 문서의 3D 사슬을 다루며, 다른 종류는 아직 근거 자료가 없다고 말합니다. Studio의 3D 결과에는 닫힌 줄 "이 답을 어디까지 믿어도 되나?"로 들어 있고, 프로그램은 `simcase.evidence_of_types`로 물을 수 있습니다. 당신의 문제를 검사하는 것은 아니며, 저장되는 파일은 바뀌지 않습니다. 자료는 `tools/result_evidence.py`가 문서에서 옮기고, 둘이 다르면 CI가 실패합니다. [결과를 어디까지 믿어도 되는지 보기](results/evidence.md)를 보십시오.
