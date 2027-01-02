# Fixed

## English

- Studio's 3D page refuses, before the document changes, a physics switch that the model's materials rule out, in words that name the material and the property to change first: Time dependent, Electric currents, Solid mechanics, Structure, Natural frequencies, the nonlinear kinds, Explicit dynamics and the Other physics menu on a model whose regions name a physmat library material (those readers take only local properties; the refusal names each library material and where the geometry uses it), and Acoustic pressure or Acoustic modes on a model of solids (each material that gives `youngs_modulus` or `poisson_ratio`, and that a fluid gives `mass_density` and `speed_of_sound`). A moving conductor keeps its body: renaming the feature or layer it moves renames the motion's region, and deleting it, making it void or giving it a material without `electrical_conductivity` is refused by name. Before, each of these edits left a document that only Run refused, with no way out on the page but Undo. Switches on other materials are as before.

## 한국어

- Studio의 3D 페이지는 모델의 재료가 막는 물리 전환을 문서가 바뀌기 전에 거부하고, 먼저 바꿀 재료와 물성을 이름으로 밝힙니다. 영역이 physmat 라이브러리 재료를 가리키는 모델에서 시간 의존, 전류, 고체역학, 구조, 고유진동수, 비선형 종류, 양해법 동역학과 다른 물리 메뉴(그 판독기는 로컬 물성만 받음; 거부는 라이브러리 재료마다 형상의 어디에서 쓰는지 밝힘), 그리고 고체 모델에서 음압과 음향 모드(`youngs_modulus`나 `poisson_ratio`를 주는 재료마다, 유체는 `mass_density`와 `speed_of_sound`를 준다는 것)이 그렇습니다. 움직이는 도체는 몸을 지킵니다: 움직이는 특징이나 층의 이름을 바꾸면 운동의 region도 바뀌고, 그것을 지우거나 비우거나 `electrical_conductivity`가 없는 재료를 주면 이름을 밝혀 거부합니다. 전에는 이 편집마다 실행만 거부하는 문서가 남았고, 페이지에서는 실행 취소 말고 나갈 길이 없었습니다. 다른 재료에서의 전환은 전과 같습니다.
