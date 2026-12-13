# Added

## English

- Docs: **the planned CAD document version 11 contract** (a draft for review) for the second part of stage 6 of Studio CAD (6b): static linear elasticity and one-way thermal stress. It adds the elastic material properties (`young_modulus`, `poisson_ratio`, `thermal_expansion`), the study kinds `structural` and `thermo_structural` (loaded by a steady heat solve, or by a named transient heat or Joule study at its end time, against a `reference_kelvin`), and a structural condition category of supports (`fixed`, `displacement`, `symmetry`) and loads (`pressure`, `force`). It fixes the refusal of models free to move or turn (`CAD_STRUCTURE_ANCHOR`), meeting supports, symmetry faces, the engine connection through a new mesh-level simcase wrapper, the record `cad-structural-v1` with displacement, von Mises and principal stress fields, reactions, a force balance and a work check, the upgrade from version 10, who changes what and the questions of its review with their answers. Studio does not read or write version 11 yet. [CAD document version 11](docs/packages/simcase/cad_document_v11.md).

## 한국어

- 문서: Studio CAD 6단계 둘째 부분(6b), 곧 정적 선형 탄성과 단방향 열응력을 위한 **계획된 CAD 문서 버전 11 계약**(검토용 초안)을 적었습니다. 탄성 재료 속성(`young_modulus`, `poisson_ratio`, `thermal_expansion`), 스터디 종류 `structural`과 `thermo_structural`(정상 열 풀이, 또는 이름으로 가리킨 과도 열이나 줄 스터디의 끝 시각 온도를 `reference_kelvin`에 대해 하중으로 받음), 지지(`fixed`, `displacement`, `symmetry`)와 하중(`pressure`, `force`)으로 된 구조 조건 범주를 더합니다. 움직이거나 돌 수 있는 모델의 거부(`CAD_STRUCTURE_ANCHOR`), 만나는 지지, 대칭 면, 새 메시 수준 simcase 감싸기를 통한 엔진 연결, 변위·von Mises·주응력 장과 반력, 힘 균형, 일 검사를 담은 기록 `cad-structural-v1`, 버전 10에서 올리기, 갈래별 몫, 검토 질문과 그 답도 정합니다. Studio는 아직 버전 11을 읽거나 쓰지 않습니다. [CAD 문서 버전 11](packages/simcase/cad_document_v11.md).
