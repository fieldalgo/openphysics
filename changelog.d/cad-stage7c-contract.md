# Added

## English

- `simcase`: **The contract for CAD stage 7c: contact pairs after a part is replaced, and the supported scale and accuracy.** When an assembly part is replaced or a STEP file is imported again, the touching pairs before and after are matched by their patch (instances, surface kind, centroid, normal, area), a `separated` state carries over to a matched pair, and pairs that cannot be matched are flagged for the user and recorded with the run; a new operation replaces a STEP file's text. `cad_support.md` will publish, from registered cases and recorded runs only, the tested range, accuracy against independent references, and the time and memory model with its stated limits. No new document version.

## 한국어

- `simcase`: **CAD 7c단계 계약: 부품을 바꾼 뒤의 접촉 쌍, 그리고 지원하는 규모와 정확도.** 조립체의 부품을 바꾸거나 STEP 파일을 다시 가져오면 바뀌기 전과 뒤의 닿는 쌍을 패치(인스턴스, 곡면 종류, 중심, 법선, 넓이)로 맞추고, 맞춰진 쌍으로 `separated` 상태가 이어지며, 맞출 수 없는 쌍은 사용자에게 표시하고 실행과 함께 기록합니다. 새 연산이 STEP 파일의 글을 바꿉니다. `cad_support.md`는 등록 사례와 기록된 실행에서만 시험한 범위, 독립 기준에 대한 정확도, 그리고 밝힌 한계와 함께 시간과 메모리 모형을 공개할 것입니다. 새 문서 버전은 없습니다.
