# Changed

## English

- Studio CAD: **an edit that changes no feature no longer rebuilds a part.** Adding a material, a heat source or a condition replayed the whole model, 34 s on NIST STC-07 inside an enclosure. A rebuild now keeps its bodies, measures and contacts by the geometry alone, and such an edit draws them, in 0.3 s there; undo and redo do too. The first count, mesh or run after a rebuild starts from the same model: 18 s instead of 41 s there. Replies are the same to the byte. A request refused for time while it samples says with `model_kept` when asking again starts further on. Replays take at most half of the import cache. An assembly's rebuild is unchanged. [Version 16 section 10](docs/packages/simcase/cad_document_v16.md).

## 한국어

- Studio CAD: **형상을 바꾸지 않는 편집은 이제 부품을 다시 만들지 않습니다.** 재료나 열원, 조건을 더하면 모델 전체를 재생했고, 둘레 상자(인클로저) 안의 NIST STC-07에서는 34초가 들었습니다. 이제 다시 만들기가 물체와 측정값, 접촉을 형상만을 키로 간직하고, 이런 편집은 그것을 그려 같은 모델에서 0.3초에 끝납니다. 실행 취소와 다시 실행도 같습니다. 다시 만든 뒤의 첫 셈, 메시, 실행도 같은 모델에서 시작해, 같은 모델에서 41초 대신 18초 걸립니다. 응답은 바이트까지 같습니다. 샘플링 중에 시간 때문에 거부된 요청은 다시 물으면 더 나아간 곳에서 시작하는지를 `model_kept`로 알립니다. 재생의 파일은 가져오기 캐시의 절반까지만 차지합니다. 조립체를 다시 만드는 것은 그대로입니다. [버전 16 10절](packages/simcase/cad_document_v16.md).
