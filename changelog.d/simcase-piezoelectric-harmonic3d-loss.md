# Added

## English

- `simcase`: **material losses in `piezoelectric.harmonic3d`.** `materials.<m>.mechanical_loss_factor` (eta, `c^E (1 - i eta)`) and `materials.<m>.loss_tangent` (tan delta, `eps^S (1 + i tan delta)`), each in `[0, 1]`, reach the engine's new loss arguments as region tables. With a loss, a frequency at the lossless resonance gives a finite response instead of a refusal. Other types refuse the keys. Viscous damping keys stay refused, and the message names the material losses. A lossy document equals the direct engine call bit for bit, and zero losses equal the lossless document. [Piezoelectric harmonic documents](docs/packages/simcase/piezoelectric_harmonic3d.md).

## 한국어

- `simcase`: **`piezoelectric.harmonic3d`의 재료 손실.** `materials.<m>.mechanical_loss_factor`(eta, `c^E (1 - i eta)`)와 `materials.<m>.loss_tangent`(tan delta, `eps^S (1 + i tan delta)`)는 각각 `[0, 1]` 안의 값이며, 영역 표로 엔진의 새 손실 인자에 갑니다. 손실이 있으면 손실 없는 공진 진동수에서도 거부 대신 유한한 응답을 냅니다. 다른 타입은 키를 거부합니다. 점성 감쇠 키는 계속 거부하고, 메시지가 재료 손실을 알려 줍니다. 손실 있는 문서는 엔진 직접 호출과 비트까지 같고, 손실 0은 손실 없는 문서와 같습니다. [압전 조화 응답 문서](packages/simcase/piezoelectric_harmonic3d.md).
