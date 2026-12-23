# Changed

## English

- Tests: **the stage 10 replacement cases (IA18 to IA21) compare within the registered model size.** Their translation and box tolerances were 1e-9 of a fixed 100 mm. They are now 1e-9 of section 12's model size: the diagonal of the placed boxes' bounding box, from the expected listing or from the case's expected boxes, divided by 25.4 for an inch document. This is the registered rule, a little tighter than before.

## 한국어

- 테스트: **10단계 교체 사례(IA18~IA21)를 등록된 모델 크기로 비교합니다.** 이동과 상자의 허용오차는 고정된 100 mm의 1e-9였습니다. 이제 §12의 모델 크기, 곧 배치된 상자들의 경계 상자 대각선의 1e-9입니다. 대각선은 기대 목록이나 사례의 기대 상자에서 구하고, 인치 문서에서는 25.4로 나눕니다. 등록된 규칙 그대로이며 전보다 조금 엄격합니다.
