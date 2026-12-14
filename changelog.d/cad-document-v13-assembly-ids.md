# Fixed

## English

- `simcase`: **Studio's physics operations take new IDs from a CAD document version 13 assembly's own namespace.** Applying a condition to an instance face, or adding a material or a study to an assembly, failed reading the assembly's commands, which it does not have. New IDs now come from the assembly's `next_id`, past every part definition, instance, constraint, material, condition and study ID. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **Studio의 물리 연산이 CAD 문서 버전 13 조립체 자신의 이름공간에서 새 ID를 받습니다.** 인스턴스 면에 조건을 걸거나 조립체에 재료나 스터디를 더하면, 조립체에 없는 명령을 읽다가 실패했습니다. 이제 새 ID는 조립체의 `next_id`에서 나오며, 모든 부품 정의, 인스턴스, 구속, 재료, 조건, 스터디 ID를 건너뜁니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
