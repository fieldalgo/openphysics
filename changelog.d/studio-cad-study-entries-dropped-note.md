# Fixed

## English

- Studio CAD: after a study's Apply, the study panel no longer says "Entries not applied to … were dropped" when nothing was dropped. Apply draws the panel again twice: at once, with the study as it was, and again when the edit is recorded, with no wait when the model's replay is answered from the cache (for example structural → thermo_structural → structural). The first drawing saved the entries again without the mark that Apply had sent them, so the second took them as dropped by another edit. The mark now names the study that Apply makes and stays with the entries through that first drawing; entries taken away by an undo, a redo or another edit are still said to be dropped. [Studio workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- Studio CAD: 스터디에 적용을 누른 뒤, 버린 입력이 없는데도 스터디 패널이 "…에 적용하지 않은 입력을 버렸습니다"라고 말하던 문제를 고쳤습니다. 적용은 패널을 두 번 다시 그립니다. 한 번은 곧바로 이전 스터디로, 또 한 번은 편집이 기록될 때이며, 모델의 재생이 캐시에서 답해지면(예: 구조 → 열-구조 → 구조) 기다림 없이 그려집니다. 첫 번째 그리기가 입력을 적용이 붙인 표시 없이 다시 저장해, 두 번째 그리기가 다른 편집이 버린 입력으로 여겼습니다. 이제 표시는 적용이 만드는 스터디를 가리키고 첫 번째 그리기에도 입력과 함께 남습니다. 되돌리기, 다시 실행이나 다른 편집이 없앤 입력은 여전히 버렸다고 알립니다. [Studio 작업 공간 안내](packages/simcase/workspace.md).
