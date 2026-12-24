# Added

## English

- `simcase`, `galerkin`: **a harmonic sweep that steps over a resonance now says so.** With 20 frequencies up to 6 times the first resonance and 2 % damping, 33 of 40 boxes missed the largest amplitude by more than 10 %, without a word. `mechanics.harmonic3d` looks for the strongest resonance between its frequencies and solves for the response there: `W-RESONANCE-SKIPPED` from 5 frequencies on, the note `I-RESONANCE-SKIPPED` for 3 or 4, with the frequency, the amplitude and the spacing to use. The search takes about as long as two frequencies, on small meshes up to seven. New `structural_harmonic3d.skipped_resonance`. The shipped example `harmonic_plate` gets the note: 417 Hz, 17 times its largest amplitude.
- `W-FEW-TIME-STEPS` of `mechanics.transient3d` also tells when the lengthened period has added up over many periods until the history is late, although its largest displacement is right, and gives the time step to use.
- The summary of `mechanics.harmonic3d` gives the damping ratio at each frequency (`modal_damping_ratio`) when the document has damping.
- The results are unchanged.

## 한국어

- `simcase`, `galerkin`: **조화 응답의 훑기가 공진을 건너뛰면 이제 알립니다.** 감쇠 2 %에서 첫 공진의 6배까지 주파수 20개로 훑으면 상자 40개 가운데 33개가 가장 큰 진폭을 아무 말 없이 10 % 넘게 놓쳤습니다. `mechanics.harmonic3d`는 주파수 사이의 가장 센 공진을 찾아 그곳의 응답을 풉니다. 5개부터는 `W-RESONANCE-SKIPPED`, 3–4개이면 안내 `I-RESONANCE-SKIPPED`이고, 주파수와 진폭과 쓸 간격을 적습니다. 찾는 데 주파수 두 개쯤, 작은 메시에서는 일곱 개까지의 시간이 듭니다. 새 `structural_harmonic3d.skipped_resonance`. 함께 배포하는 예제 `harmonic_plate`에는 안내가 붙습니다. 417 Hz에서 적힌 가장 큰 진폭의 17배입니다.
- `mechanics.transient3d`의 `W-FEW-TIME-STEPS`는 늘어난 주기가 여러 주기에 걸쳐 쌓여, 가장 큰 변위는 맞지만 이력이 늦어진 경우도 알리고 쓸 시간 단계를 적습니다.
- `mechanics.harmonic3d`의 요약은 감쇠가 있으면 주파수마다의 감쇠비(`modal_damping_ratio`)를 적습니다.
- 결과는 바뀌지 않습니다.
