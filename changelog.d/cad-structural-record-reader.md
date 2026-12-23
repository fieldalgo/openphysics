# Added

## English

- `simcase`: **Studio reads the `cad-structural-v1` record of a structural or thermo-structural study.** `isCadStructuralRecord` checks the record's fields, that the reactions and loads name the document's supports and loads, that the force balance and the two works agree within 10⁻⁹ of their scales, that a structural study's stress work is twice its strain energy, that overlaps name separated pairs only, the heat part of a thermo-structural record, and, with maps kept, the stress fields and the surface ranges. Its tests compare the structural solve's records with closed forms for a bar in tension and for heated plates that are free, clamped, expanding into each other or heated by a Joule study. [CAD document version 11](docs/packages/simcase/cad_document_v11.md#15-implementation-notes).

## 한국어

- `simcase`: **Studio가 구조·열-구조 스터디의 `cad-structural-v1` 기록을 읽습니다.** `isCadStructuralRecord`는 기록의 필드, 반력과 하중이 문서의 지지와 하중을 가리키는지, 힘 균형과 두 일이 척도의 10⁻⁹ 안에서 맞는지, 구조 스터디의 응력 일이 변형 에너지의 두 배인지, 겹침이 떨어진 쌍만 가리키는지, 열-구조 기록의 열 부분, 그리고 maps가 있으면 응력 장과 표면 범위를 검사합니다. 시험은 구조 풀이의 기록을 인장 막대, 그리고 자유·고정·서로를 향해 팽창하는·줄 발열로 가열한 판의 닫힌 식과 비교합니다. [CAD 문서 버전 11](packages/simcase/cad_document_v11.md#15-구현-노트).
