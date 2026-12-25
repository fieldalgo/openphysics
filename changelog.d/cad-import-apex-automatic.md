# Added

## English

- CAD worker: **an import sets a cone's apex rows onto its apex by itself, and says so** (contract version 16 section 4.11). This applies to a closed solid whose kernel check fails only SMLib's cone apex tests (`SmSurface #5` and `SmSurfOfRevolution #10`, on cones). Every row it moves must lie within 0.001 mm of the apex, and the result must pass the whole check. The solid then opens valid, and both the import entry and the listing give `read_fix`: `{"method": "apex", "rows", "largest_move_mm"}`. If any condition fails, nothing moves and the import goes on as before; an `invalid` refusal then says why the fix did not apply. An import with `accept` does not apply the fix, so a saved document reads its solid as before. Files that open now give the same bytes. NIST STC-07 (AP242 edition 3; 16 rows, up to 5.78e-6 mm) is expected to open valid this way. This has not yet been run on that file.

## 한국어

- CAD 작업기: **가져오기가 원뿔 꼭짓점의 줄을 스스로 꼭짓점에 맞추고 알립니다**(계약 버전 16 4.11절). 커널 검사가 SMLib의 원뿔 꼭짓점 시험(원뿔에서의 `SmSurface #5`, `SmSurfOfRevolution #10`)으로만 실패하는 닫힌 솔리드가 대상입니다. 옮기는 줄은 모두 꼭짓점에서 0.001 mm 안에 있어야 하고, 결과는 검사 전체를 통과해야 합니다. 그러면 솔리드는 유효하게 열리고, 가져오기 항목과 목록은 `read_fix`(`{"method": "apex", "rows", "largest_move_mm"}`)를 줍니다. 조건 하나라도 아니면 아무것도 옮기지 않고 가져오기는 전과 같이 갑니다. 이때 `invalid` 거부는 고침이 왜 적용되지 않았는지 말합니다. `accept`가 붙은 가져오기는 고침을 적용하지 않으므로, 저장된 문서는 솔리드를 전과 같이 읽습니다. 지금 열리는 파일은 같은 바이트를 줍니다. NIST STC-07(AP242 3판, 줄 16개, 최대 5.78e-6 mm)은 이렇게 유효하게 열릴 것으로 봅니다. 그 파일에서는 아직 돌리지 않았습니다.
