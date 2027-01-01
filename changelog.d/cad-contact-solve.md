# Added

## English

- simcase: **A structural study solves its pairs in `contact` at element order 1.** The server hands each group of bonded bodies to galerkin's matched contact solve through the new `simcase.solve_matched_contact3d`, with the supports and the contacts holding the bodies together. The record gains `values.contacts` after `overlaps`, `contact_work_j` after `stress_work_j`, `warnings` last, `field.contacts` and `surface.contact_pressure`; the summary gains `contacts/<tag>/normal_force_n`, `area_mm2`, `max_pressure_pa` and `max_gap_mm`. A group left free is refused with `CAD_STRUCTURE_ANCHOR` `contact_free`, a load that lifts bodies off with `CAD_STRUCTURE` `contact_lifts`, an undecided position with `contact_unfixed`; order 2 with a pair in contact is refused for now. Documents without a pair in contact solve as before. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **구조 스터디가 `contact` 짝을 요소 차수 1에서 풉니다.** 서버는 접합된 바디 묶음마다 새 `simcase.solve_matched_contact3d`를 거쳐 galerkin의 맞춘 접촉 풀이에 넘기고, 지지와 접촉이 함께 바디를 잡습니다. 기록에는 `overlaps` 뒤에 `values.contacts`, `stress_work_j` 뒤에 `contact_work_j`, 맨 끝에 `warnings`, 그리고 `field.contacts`와 `surface.contact_pressure`가 더해지고, 요약에는 `contacts/<tag>/normal_force_n`, `area_mm2`, `max_pressure_pa`, `max_gap_mm`가 더해집니다. 자유로 남은 묶음은 `CAD_STRUCTURE_ANCHOR` `contact_free`로, 바디를 들어 올리는 하중은 `CAD_STRUCTURE` `contact_lifts`로, 정해지지 않은 자리는 `contact_unfixed`로 거절하며, 접촉 짝이 있는 2차는 당분간 거절합니다. 접촉 짝이 없는 문서는 전처럼 풉니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
