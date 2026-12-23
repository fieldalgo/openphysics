# Fixed

## English

- Studio, explicit dynamics: **the colour bar names the field shown.** The contact force was titled "Surface temperature" in K because the colour bar was not given the run's document; it now reads the contact force in N, and every field its own unit. [Studio: explicit dynamics](docs/packages/simcase/studio_3d.md#explicit-dynamics).
- Studio, explicit dynamics: **a section's cut is of the field and output time shown.** The cut request and its Cut (CSV) link carried neither, so a cut at 1 ms coloured by |v| showed |u| at the last time, in K. Both now carry the shown field and time (for every kind, the CSV asks for the same cut as the picture), and a cut of a field takes the server's unit. [Studio: explicit dynamics](docs/packages/simcase/studio_3d.md#explicit-dynamics).
- Studio, explicit dynamics: **a run opens at its own last output.** The output chosen on the slider was kept across models, so another model's run opened at the old index ("t = NaN us (26 of 4)") with no picture; it is now cleared when a model opens or a run is added, and an index that is not one of the run's outputs shows its last. [Studio: explicit dynamics](docs/packages/simcase/studio_3d.md#explicit-dynamics).
- Studio, explicit dynamics: **the momentum change is named for what it is.** The values called the body's momentum change over the run the contact's impulse; with a support, prescribed motion, load or damping it is not. It is now "Momentum change over the run (impulse of every force)", and the forces the document adds besides the contact are named beside it. [Studio: explicit dynamics](docs/packages/simcase/studio_3d.md#explicit-dynamics).
- Studio, explicit dynamics: **a stop is shown as current only for the model that ran.** After an edit, the banner of a stopped run still read as the current model's; it now says that an earlier version of the model stopped and that the model has been edited since. [Studio: explicit dynamics](docs/packages/simcase/studio_3d.md#explicit-dynamics).

## 한국어

- Studio 양해법 동역학: **색 막대가 보이는 장을 이름 붙입니다.** 색 막대가 실행의 문서를 받지 못해 접촉력이 K 단위의 "Surface temperature"로 붙었습니다. 이제 접촉력은 N으로, 각 장은 제 단위로 읽힙니다. [Studio: 양해법 동역학](packages/simcase/studio_3d.md#양해법-동역학).
- Studio 양해법 동역학: **단면은 보이는 장과 출력 시각의 단면입니다.** 단면 요청과 Cut (CSV) 링크가 둘 다 싣지 않아, 1 ms에서 |v|로 칠한 단면이 마지막 시각의 |u|를 K로 보였습니다. 이제 둘 다 보이는 장과 시각을 싣고(모든 종류에서 CSV는 그림과 같은 단면을 요청), 장의 단면은 서버의 단위를 씁니다. [Studio: 양해법 동역학](packages/simcase/studio_3d.md#양해법-동역학).
- Studio 양해법 동역학: **실행은 제 마지막 출력에서 열립니다.** 슬라이더에서 고른 출력이 모델을 넘어 남아, 다른 모델의 실행이 옛 번호("t = NaN us (26 of 4)")로 그림 없이 열렸습니다. 이제 모델을 열거나 실행을 더하면 지워지고, 실행의 출력이 아닌 번호는 마지막 출력을 보입니다. [Studio: 양해법 동역학](packages/simcase/studio_3d.md#양해법-동역학).
- Studio 양해법 동역학: **운동량 변화를 그 자체로 이름 붙입니다.** 값 표가 실행 동안 물체의 운동량 변화를 접촉의 충격량이라 했지만, 지지·정해진 운동·하중·감쇠가 있으면 그렇지 않습니다. 이제 "Momentum change over the run (impulse of every force)"이며, 문서가 접촉 말고 더하는 힘을 그 곁에 밝힙니다. [Studio: 양해법 동역학](packages/simcase/studio_3d.md#양해법-동역학).
- Studio 양해법 동역학: **멈춤은 실행한 모델에만 현재의 것으로 보입니다.** 고친 뒤에도 멈춘 실행의 알림이 지금 모델의 것처럼 읽혔습니다. 이제 모델의 이전 판이 멈췄고 그 뒤 모델이 고쳐졌다고 말합니다. [Studio: 양해법 동역학](packages/simcase/studio_3d.md#양해법-동역학).
