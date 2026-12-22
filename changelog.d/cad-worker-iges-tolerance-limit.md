# Added

## English

- Studio CAD support page: **an IGES section with the tolerance limit**, in the words of the version 16 draft's section 4.6. An IGES file states one resolution for the whole model (Global parameter 19), and the reader cuts it to 0.05 mm, while a STEP file states the tolerances its own system kept. So a part that closes only in a narrow window near its original tolerance can replay from STEP and read as needing repair from IGES; such a part is refused as a wide gap is, with `CAD_IMPORT` `invalid`. NIST CTC-05, written to IGES by cadmpeg, is such a part. The worker does not choose a tolerance the file does not state.

## 한국어

- Studio CAD 지원 페이지: **IGES 절과 공차 한계를 더했습니다.** 문구는 버전 16 초안 4.6절과 같습니다. IGES 파일은 모델 전체에 해상도 하나만 적고(Global 매개변수 19), 읽기는 그것을 0.05 mm로 자릅니다. STEP 파일은 그 시스템이 지킨 허용 오차를 적습니다. 그래서 원래 허용 오차 근처의 좁은 창에서만 닫히는 부품은 STEP으로는 재생되어도 IGES로는 수리가 필요하다고 읽힐 수 있으며, 그런 부품은 넓은 틈처럼 `CAD_IMPORT` `invalid`로 거부합니다. cadmpeg로 IGES로 쓴 NIST CTC-05가 그런 부품입니다. 작업기는 파일이 적지 않은 공차를 고르지 않습니다.
