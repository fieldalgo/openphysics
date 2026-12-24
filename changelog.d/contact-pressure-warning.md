# Changed

## English

- `galerkin`, `simcase`: **contact solves say when only the largest pressure is wrong (`ContactPressureWarning`, `W-CONTACT-PRESSURE`).** With 3 to 6 elements from the middle of a contact patch to its edge the contact force is right within a few per cent, and the largest pressure was 1.2 to 1.6 times Hertz's without a word. It is said now, also when the pressures of neighbouring nodes alternate near a Poisson's ratio of 0.5. `CoarseContactWarning` and `W-CONTACT-COARSE` cover every patch of fewer than 3 elements to its edge, whose force is wrong too. Elements that are too deep below a fine surface are reported in the same two ways, in finite-strain 2D contact as well. The summaries of `mechanics.contact2d` and `mechanics.contact3d` give the count as `elements_to_edge`. Results are unchanged. [Elements across the contact](docs/packages/simcase/mechanics_contact3d.md#elements-across-the-contact).

## 한국어

- `galerkin`, `simcase`: **접촉 풀이가 최대 압력만 틀린 경우를 알립니다(`ContactPressureWarning`, `W-CONTACT-PRESSURE`).** 접촉 영역의 가운데에서 가장자리까지 요소가 3~6개면 힘은 몇 % 안에서 맞지만, 최대 압력은 헤르츠의 1.2~1.6배인데 아무 말이 없었습니다. 이제 알립니다. 푸아송 비가 0.5에 가까워 이웃한 절점의 압력이 번갈아 높고 낮을 때도 알립니다. `CoarseContactWarning`과 `W-CONTACT-COARSE`는 가장자리까지 요소가 3개보다 적은 모든 접촉을 알리며, 이때는 힘도 틀립니다. 고운 표면 아래의 요소가 너무 깊을 때도 같은 두 가지로 알리며, 유한 변형 2차원 접촉에서도 알립니다. `mechanics.contact2d`와 `mechanics.contact3d`의 요약에 그 수를 `elements_to_edge`로 적습니다. 결과는 바뀌지 않습니다. [접촉 영역의 요소 수](packages/simcase/mechanics_contact3d.md#접촉-영역의-요소-수).
