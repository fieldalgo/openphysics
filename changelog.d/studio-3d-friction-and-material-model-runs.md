# Added

## English

- `simcase`: **Studio's 3D run takes frictional contact and reports the hyperelastic material model.** A `mechanics.contact3d` document with a `friction_coefficient` (on the entry or a pair) runs along its load factors, where it failed before. Every answer is of one load step (`step`), and every field is kept at every step. New fields: the contact state (0 open, 1 stick, 2 slip), the tangential traction and the slip. The values add stick and slip counts per pair and a row per load step. The record is `mechanics-contact3d-friction-run-v1`; frictionless documents are unchanged. A large-deformation run's values name its `model`. The route's arrays equal `simcase.run` and the CLI within 10⁻⁹ of each array's largest entry. [Studio 3D](docs/packages/simcase/studio_3d.md#friction-and-material-models).

## 한국어

- `simcase`: **Studio 3D 실행이 마찰 접촉을 받고 초탄성 재료 모형을 알립니다.** `friction_coefficient`(항목이나 쌍)가 있는 `mechanics.contact3d` 문서는 전에는 실패했지만 이제 하중 계수를 따라 실행합니다. 모든 답은 하중 단계 하나(`step`)의 것이고, 모든 필드가 모든 단계에 남습니다. 새 필드는 접촉 상태(0 열림, 1 고착, 2 미끄럼), 접선 표면력, 미끄럼입니다. 값에는 쌍별 고착·미끄럼 수와 하중 단계마다 한 줄이 더해집니다. 기록은 `mechanics-contact3d-friction-run-v1`이고 마찰 없는 문서는 그대로입니다. 대변형 실행의 값은 `model`을 밝힙니다. 경로의 배열은 `simcase.run`·CLI와 각 배열 최대 성분의 10⁻⁹ 안에서 같습니다. [Studio 3D](packages/simcase/studio_3d.md#마찰과-재료-모형).
