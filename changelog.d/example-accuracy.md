# Changed

## English

- Examples: **values that were wrong by more than 5 % are corrected** in eight examples, without an example taking more than twice its time. `motor_bracket_modes` gives its
  first frequency as 465 Hz instead of 594 Hz (true: 410 Hz; links take linear tetrahedra only), `piezoelectric_bimorph` a motion of 6.87 µm instead of 4.54 µm,
  `transient_eddy_capacitor_discharge` a largest loss of 191 W instead of 202 W and `cohesive_double_cantilever_beam` a crack growth of 2.73 mm instead of 2.97 mm.
  `prestressed_harmonic_tension_bar` answers at 1250 and 1400 Hz instead of 1300 and 1350 Hz, which stood too close to the resonance. The Python examples
  `cantilever_frequency_response_3d.py`, `cantilever_random_vibration_3d.py` and `structural_transient_3d.py` use ten-node tetrahedra. A new page lists
  [every other value that is off or grows with the mesh](docs/packages/simcase/example_accuracy.md), and what to read instead. No solver changed.

## 한국어

- 예제: 여덟 예제에서 **5 % 넘게 틀리던 값을 바로잡았습니다.** 시간이 두 배를 넘게 된 예제는 없습니다. `motor_bracket_modes`의 첫 진동수는 594 Hz가 아니라 465 Hz이고(참값 410 Hz. 링크는
  1차 사면체만 받습니다), `piezoelectric_bimorph`의 변위는 4.54 µm가 아니라 6.87 µm, `transient_eddy_capacitor_discharge`의 최대 손실은 202 W가 아니라 191 W,
  `cohesive_double_cantilever_beam`의 균열이 자란 길이는 2.97 mm가 아니라 2.73 mm입니다. `prestressed_harmonic_tension_bar`는 공진에 너무 가깝던 1300, 1350 Hz 대신
  1250, 1400 Hz에서 답합니다. Python 예제 `cantilever_frequency_response_3d.py`, `cantilever_random_vibration_3d.py`, `structural_transient_3d.py`는 10절점 사면체를
  씁니다. [그 밖에 벗어나거나 메시에 따라 커지는 값을 모두](packages/simcase/example_accuracy.md) 새 쪽에 적고, 대신 읽을 값을 밝혔습니다. 해석기는 바뀌지 않았습니다.
