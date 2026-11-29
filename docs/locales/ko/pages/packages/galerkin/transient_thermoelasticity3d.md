# 온도 이력으로 계산하는 준정적 3D 열탄성

[English](../../../../../packages/galerkin/transient_thermoelasticity3d.md) | **한국어**

`galerkin.transient_thermoelasticity3d`에서
`solve_thermoelasticity_history_3d`를 가져옵니다. `time`은 초 단위의
유한하고 엄격히 증가하는 `(S,)` 배열입니다. `temperature`는 켈빈
단위의 유한한 비음수 `(S, N)` 배열입니다. 각 행은 동일한 미터 단위
`Mesh3D`의 절점 순서를 따릅니다. 과도 열전도 결과의 `time`과
`temperature`를 그대로 전달할 수 있습니다.

재료·구속·하중 키워드는 [정적 3D 솔버](thermoelasticity3d.md)와 같습니다.
각 표본은 해당 온도에서의 독립 탄성 평형으로 풀며, 미소 변형과 준정적
응답을 가정합니다. 기본값은 초기 시점을 포함한 모든 저장 시점입니다.
`sample_indices`를 제공할 때는 0부터 시작하며 중복 없이 엄격히
증가해야 합니다. 히터 주기를 확인하려면 초기 시점, 히터를 끈 시점과
냉각 시점을 포함합니다. 솔버는 선택된 행을 계산하기 전에 전체 입력
이력을 검증합니다.

결과에는 선택된 초 단위의 `time` 배열, `sample_indices` 튜플과 정적
탄성 결과를 담은 `steps` 튜플이 있습니다. 각 단계는 미터 단위 변위,
무차원 전체 변형률, Pa 단위 응력, N 단위 절점 반력을 제공합니다.
호출 이후 원본 이력을 수정해도 선택 결과는 유지됩니다.

시험은 해석적으로 구한 히터 가열·냉각 온도를 실제 탄성 솔버에 전달합니다.
완전 구속 응력과 반력은 수압 응력 기준해와 비교하고, 자유팽창과 비균일
절점 온도에서의 두 재료 응답도 확인합니다.

## 히터 펄스에 따른 휨과 접합력

온도 해석에 사용한 분리 절점 메시와 온도 이력을 그대로 구조 해석에 넘깁니다.
기계적으로 접합된 면은 같은 변위를 가지며 양쪽 온도는 다를 수 있습니다.
선택한 시각들은 강성행렬의 분해 결과를 함께 사용합니다.

```python
history = solve_thermoelasticity_history_3d(
    mesh, time=heat.time, temperature=heat.temperature, sample_indices=[0, 16, 32],
    stress_free_temperature=300., linear_expansion_coefficient=expansion,
    youngs_modulus=young, poisson_ratio=nu, prescribed_displacement=clamp,
    bonded_interfaces=[("heater_z0", "substrate_z1")],
)
heater_nodes = mesh.boundary["heater_z0"]
force_on_heater = history.steps[1].bond_force[heater_nodes]  # N per node, global xyz
```

[접합 히터 예제](../../../../../../examples/galerkin/bonded_heater_3d.py)는 1 V를
1초간 인가해 2 J를 공급한 다음 1초간 냉각합니다. 길이 10 mm, 폭 8 mm,
두께 1.5 mm의 기판 위에 0.5 mm 히터가 있습니다. 기판의 x = 0 끝면을
고정하고 바닥을 300 K로 유지합니다. 열접촉 전도도는 5,000 W/(m² K)입니다.
기판/히터에 가정한 등방성 물성은 탄성계수 300/130 GPa, 푸아송비 0.22/0.28,
열팽창계수 7.0/2.6 × 10⁻⁶/K입니다.

끝단 휨은 기판 자유단 단면에서 면적 평균한 z방향 변위입니다. 히터 쪽이
+z입니다. 히터에는 외부 기계 하중이 없어 히터 측 접합면 전체의 힘은 합하면
0입니다. 예제는 **자유단 쪽 절반**(5 ≤ x ≤ 10 mm, 40 mm²)에서 기판이
히터에 가하는 힘을 계산합니다. 영역 경계에 놓인 절점의 힘은 그 절점의
담당 면적 중 영역 안에 속하는 비율로 나누어 셉니다. 축방향 힘 Fx가 음수이면
고정단 쪽입니다. Fz는 그 영역에 수직으로 작용하는 힘입니다.

저장소 루트에서 다음 명령으로 세밀한 메시의 결과를 재현할 수 있습니다.

```sh
python examples/galerkin/bonded_heater_3d.py --refined
```

선형 사면체 138,240개와 시간 간격 1/64초를 사용하면 차단 순간 끝단 변위는
−0.4484 µm, 축방향 힘은 −1.8900 N입니다. 1초 더 냉각하면 각각 −0.00910 µm,
+0.00547 N입니다. 빠른 기본 예제는 2,304개 요소와 1/16초 간격에서 차단 순간
−0.3238 µm와 −3.4207 N을 줍니다. 특히 접합력을 계산할 때 메시 세분화의
영향이 큽니다.

별도 균일 가열 기준 시험의 34,560요소 모델에서 두 층 보의 이론해 대비
곡률 오차는 1.36% 이내, 끝단 휨 오차는 1.26% 이내입니다. 일정한 표면하중을
가한 시험에서는 전단 24 N과 압축 64 N을 재현합니다. 독립 scikit-fem 해석은
라그랑주 승수로 접합 구속을 적용하여 가열·냉각 중 변위, 접합력, 지지반력과
각 고체의 평형을 검산합니다.
