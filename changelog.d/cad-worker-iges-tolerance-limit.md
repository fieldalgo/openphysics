# Added

## English

- Studio CAD support page: **an IGES section with the tolerance limit.** An IGES file states one model-wide resolution (Global field 19), which the reader uses as the import tolerance, capped at 0.05 mm. A part whose edges close only near the tolerance it was modelled at can read as needing repair from IGES while its STEP replays. NIST CTC-05, written to IGES by cadmpeg, is such a part: it closes only in a narrow window around its STEP tolerance, which the IGES file does not carry. The worker does not choose a tolerance the file does not state.

## 한국어

- Studio CAD 지원 페이지: **IGES 절과 공차 한계를 더했습니다.** IGES 파일은 모델 전체에 해상도 하나만 적고(Global 19번 필드), 리더는 이를 가져오기 공차로 쓰되 0.05 mm에서 자릅니다. 모서리가 모델링한 공차 근처에서만 닫히는 부품은 STEP으로는 replay되어도 IGES로는 수리가 필요하다고 읽힐 수 있습니다. cadmpeg로 IGES로 쓴 NIST CTC-05가 그런 부품입니다. STEP 공차 근처의 좁은 창에서만 닫히는데, IGES 파일에는 그 공차가 없습니다. 작업기는 파일이 적지 않은 공차를 고르지 않습니다.
