# Changed

## English

- `simcase`: **The CAD part and analysis acceptance cases that pin the current document version expect version 12.** Part cases V1 and V5 read their fixtures as version 12 (only the version changes from version 11), V4's record embeds a version 12 document, and analysis cases H1 and V5 run with version 12. No expected physical value changes. [CAD part acceptance](docs/packages/simcase/cad_part_acceptance.md).

## 한국어

- `simcase`: **현재 문서 버전을 고정한 CAD 부품·해석 수용 사례가 버전 12를 기대합니다.** 부품 사례 V1과 V5는 고정 파일을 버전 12로 읽고(버전 11에서는 버전만 바뀜), V4의 기록은 버전 12 문서를 품으며, 해석 사례 H1과 V5는 버전 12로 실행합니다. 기대하는 물리 값은 바뀌지 않습니다. [CAD 부품 수용](packages/simcase/cad_part_acceptance.md).
