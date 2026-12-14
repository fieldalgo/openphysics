# Added

## English

- Docs: **the planned CAD document version 12 contract** (a draft for review) for the third part of stage 6 of Studio CAD (6c). It adds the study kind `sweep`, which runs one study over 2 to 16 values of one parameter (a sketch dimension, a feature field, a material property, a condition value or a body's heat source density), with each point's refusal recorded without stopping the others, and the record `cad-sweep-v1`; a summary of every result record (named numbers, each with its unit) and the comparison of two runs of one study; exports of the mesh (Gmsh MSH 4.1), the results (VTU), summaries and sweeps (CSV) and a reproduction bundle; a calibrated size and memory estimate before meshing (its structural coefficients pending) and an exact memory check after it, measured time and memory beside each record, a page of what is supported, and the notices of the worker, which is built from source and not distributed. It also lists who changes what and the questions for review. Studio does not read or write version 12 yet. [CAD document version 12](docs/packages/simcase/cad_document_v12.md).

## 한국어

- 문서: Studio CAD 6단계의 셋째 부분(6c)을 위한 **계획된 CAD 문서 버전 12 계약**(검토용 초안)을 적었습니다. 스터디 하나를 매개변수 하나(스케치 치수, 피처 필드, 재료 속성, 조건 값, 바디의 열원 밀도)의 값 2개에서 16개로 돌리는 스터디 종류 `sweep`을 더하고, 점마다의 거부는 나머지를 멈추지 않고 적으며, 기록 `cad-sweep-v1`을 정합니다. 모든 결과 기록의 요약(단위가 있는 이름 붙은 수)과 한 스터디의 두 실행 비교, 메시(Gmsh MSH 4.1)·결과(VTU)·요약과 훑기(CSV) 내보내기와 재현 꾸러미, 메시 전 보정된 크기·메모리 추정(구조 계수는 보류)과 메시 뒤 정확한 메모리 검사, 기록 곁의 측정 시간과 메모리, 지원 범위 문서, 소스에서 만들고 배포하지 않는 작업기의 고지도 정합니다. 갈래별 몫과 검토 질문도 적었습니다. Studio는 아직 버전 12를 읽거나 쓰지 않습니다. [CAD 문서 버전 12](packages/simcase/cad_document_v12.md).
