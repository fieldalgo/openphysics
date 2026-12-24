# Fixed

## English

- `simcase`: **study times too far apart for a fatigue life are told.** `results.fatigue` of a `mechanics.transient_thermoelastic3d` run gave lives up to 23 times too long for bodies that cool, without a word. The run now estimates the life that closer study times would give and warns with `W-TIME-STEP`, naming that life and how finely to cut the steps. The stored numbers are unchanged; the run takes 1.8 to 3 times as long, on small meshes up to 4.7 times. [Study times far apart](docs/packages/simcase/fatigue_life.md#study-times-far-apart).

## 한국어

- `simcase`: **피로 수명에 비해 연구 시각 사이가 너무 멀면 알립니다.** `mechanics.transient_thermoelastic3d` 실행의 `results.fatigue`는 식는 몸에서 수명을 말없이 최대 23배 길게 주었습니다. 이제 연구 시각을 더 촘촘히 했을 때의 수명을 어림해 `W-TIME-STEP`으로 경고하고, 그 수명과 간격을 얼마나 나눌지 적습니다. 저장되는 값은 그대로이고, 실행은 1.8–3배, 작은 메시에서는 최대 4.7배 걸립니다. [연구 시각 사이가 멀 때](packages/simcase/fatigue_life.md#연구-시각-사이가-멀-때).
