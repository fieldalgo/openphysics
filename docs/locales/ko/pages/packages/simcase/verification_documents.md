# 공개된 문제를 문서로 풀기

[English](../../../../../packages/simcase/verification_documents.md) | **한국어**

[문서 홈](../../index.md)

아래 문서는 저마다 답이 공개된 문제 하나를 담고 있습니다. 돌려서 비교해 보고, 고쳐서 자기 모델로 쓰십시오. 파이썬 스크립트로 된 문제는
[검증 모음](../galerkin/verification_collection.md)에 더 있습니다.

```sh
simcase run examples/simcase/verification_slot_conductor.json -o slot            # 문서 하나
python examples/simcase/verification_documents.py slot_conductor                 # 풀고 공개된 값과 나란히 출력
python examples/simcase/verification_documents.py slot_conductor --fine          # 이 쪽의 고운 메시로 같은 일
```

이름을 주지 않으면 스크립트가 전부 돌립니다. 그대로는 약 4분, `--fine`으로는 약 20분 걸립니다. 문서는 성긴 메시로 들어 있고, `--fine`은
메시만 바꿉니다.

## 결과

허용 범위는 고운 메시를 두고 문서를 처음 실행하기 전에 정했습니다. **†를 붙인 일곱은 답을 모르고 정한 것이 아닙니다.** 같은 풀이기를
파이썬에서 불러 이 문제들을 먼저 풀었고, 허용 범위를 정할 때 그 결과를 알고 있었습니다. 차이는 공개된 값에 대한 것입니다.

| 문서 (`verification_….json`) | 종류 | 비교 대상 | 공개된 값 | 고운 메시 | 차이 | 허용 |
|---|---|---|---|---|---|---|
| `surface_crack_semi_ellipse`, a/c = a/t = 0.6 | `mechanics.crack3d` | Newman과 Raju의 유한요소, NASA TP-1578 (1979), 표 I | F = 1.142, 1.182, 1.218, 1.230 | 1.128, 1.162, 1.199, 1.213 | 최대 −1.7 % | 3 % |
| `surface_crack_half_circle`, a/c = 1, a/t = 0.4 | `mechanics.crack3d` | 위와 같음 | F = 1.157, 1.104, 1.075, 1.062 | 1.160, 1.110, 1.088, 1.083 | 최대 +2.0 % | 3 % |
| `peeled_beam` † | `mechanics.cohesive3d` | Code_Aster V6.04.199의 모델 E와 F, **다른 프로그램** | 6.891, 6.789, 5.834, 5.758, 5.065, 4.933 N | 6.895, 6.752, 5.822, 5.725, 5.063, 5.004 | 최대 +1.4 % | 4 %, 마지막 둘 5 % |
| `rotating_blade_flapwise` † | `mechanics.rotating_modes3d` | Lindberg (1986), Abaqus Benchmarks Guide 2016, 1.4.7이 인용 | 23.68, 41.74, 72.10, 104.27 Hz | 23.84, 41.85, 72.08, 103.87 | 최대 +0.7 % | 2 % |
| `rotating_blade_edgewise` † | `mechanics.rotating_modes3d` | 위와 같음 | 23.68, 33.42, 51.95, 72.44 Hz | 23.84, 33.56, 51.90, 71.81 | 최대 −0.9 % | 2 % |
| `tensioned_microbeam`, 100 MPa | `mechanics.prestressed_modes3d` | Batra, Porfiri, Spinello, J. Sound Vib. 309 (2008), 표 3의 Ansys 값, **다른 프로그램** | 8.300 MHz | 8.369 | +0.8 % | 2 % |
| 같은 문제, 0과 −100 MPa | | 위와 같음 | 7.000, 5.300 MHz | 6.989, 5.215 | −0.2, −1.6 % | 1.5, 3 % |
| `plate_shear_buckling`, a/b = 1.5 | `mechanics.plate_buckling2d` | Stein과 Neff, NACA TN 1222 (1947), 표 1 | k = 7.07, 7.97 | 7.068, 7.952 | −0.02, −0.2 % | 1 % |
| 같은 문제, a/b = 2.5 | | 위와 같음 | k = 6.06, 6.29 | 6.032, 6.253 | −0.5, −0.6 % | 1 % |
| `long_cylinder_buckling` † | `mechanics.shell_buckling3d` | Timoshenko와 Gere (1961), Abaqus Benchmarks Guide 2016, 1.2.3이 인용 | 0.281 GPa | 0.2799 | −0.4 % | 2 % |
| `slot_conductor` | `em.eddy_current2d` | Konrad (1982), Ansys Verification Manual VM185가 인용 | 175 + j471 µΩ/m | 175.8 + j471.1 | +0.4, +0.02 % | 1 % |
| `graphite_crucible` | `em.induction_heating_axisymmetric` | Elmer 튜토리얼 "Induction heating of a graphite crucible", **다른 프로그램** | 18.9 W | 18.69 | −1.1 % | 3 % |
| `thermoelectric_generator` † | `thermoelectric.steady3d` | Ansys Coupled-Field Guide, 표 2.9, **다른 프로그램** | 11.07 W, 16.37 A, 1.05 W, 9.49 % | 11.10, 16.39, 1.053, 9.493 | 최대 +0.3 % | 1 %, 전력 1.5 % |
| `peltier_pulse` † | `thermoelectric.transient3d` | Snyder 등(2002)의 **측정**, 같은 안내서의 입력 목록에 적힌 값 | −63, −72, −41 °C; 시작 약 1초 뒤 최저 | −63.6, −72.6, −41.2 °C; 0.9 s | −0.6, −0.6, −0.2 K | 2, 3, 5 K; 0.5 s |
| `moisture_plate` † | `moisture.transient3d` | Crank (1975), Ansys Verification Manual VM150이 계산한 값 | 0.17105 kg/m³, 비율 0.8628 | 0.17083, 0.8619 | −0.1, −0.1 % | 0.5 % |
| `settling_spheres` | `flow.particles3d` | Mordant와 Pinton (2000)의 **측정**, arXiv:1809.08170 표 3이 인용 | Re = 41.17, 362.70, 280.42 | 44.30, 371.7, 285.1 | +7.6, +2.5, +1.7 % | 10, 4, 4 % |
| `ball_lens` | `em.rays3d` | 제조사 규격 (Hangzhou Shalom EO, 5 mm N-BK7) | 초점 거리 3.67, 뒤 초점 거리 1.17 mm | 3.636, 1.145 | −0.9 %, −0.025 mm | 1 %, 0.037 mm |
| `plate_lens` | `em.charged_particles3d` | Harting과 Read (1976), CPO 프로그램 도움말이 인용, 스스로 밝힌 정확도 1 % | f = 2.67 D, F = 1.24 D | [아래](#전자-렌즈) | | 3 % |

[`mechanics.hygrothermal3d`](moisture3d.md)에 답하는 문서는 없습니다. 팽윤 응력의 수치가 있는 출처를 찾지 못했습니다. 이 종류의 확산은
`moisture_plate`와 같은 풀이기로 풉니다.

## 전자 렌즈

D = 10 mm 떨어진 판 두 쌍이 0.1 D의 틈을 두고 100 V와 400 V로 있습니다. 100 eV 전자가 가운데 면과 나란히 들어옵니다.

| 실행 전에 정한 기준 | 측정, 판이 ±1.5 D까지 | 판정 | 판이 ±3 D까지, *사후* |
|---|---|---|---|
| K12-a: 초점 거리가 2.67 D의 3 % 이내 | 2.743 D, +2.7 % | 충족 | 2.613 D, −2.1 % |
| K12-b: 가운데에서 초점까지가 1.24 D의 3 % 이내 | 1.393 D, +12.4 % | **등록, 미충족** | 1.207 D, −2.7 % |

판이 너무 짧았습니다. 평행한 판 사이의 렌즈 전기장은 1.5 D에 있는 끝까지 닿습니다. 이 소프트웨어 없이 따로 구한 평면 해는 판이
1.5 D에서 끝나면 2.836과 1.434 D, 3 D에서 끝나면 2.668과 1.243 D입니다. 문서가 냈어야 할 값은 앞의 것이므로, 2.743 D가 범위에
든 것은 두 오차가 일부 상쇄된 덕분입니다. 들어 있는 문서는 판이 ±3 D까지입니다. 소프트웨어는 바꿀 것이 없습니다.

**광선 하나로 렌즈를 읽지 마십시오.** 푼 전기장은 사면체마다 일정합니다. 고운 메시(0.31 mm)에서도 광선 하나가 느끼는 렌즈의 세기는 약
11 % 흩어지고, 광선 20개의 평균도 출발점과 판의 두께를 바꾸면 2.61에서 2.84 D 사이로 움직였습니다. 들어 있는 메시(0.5 mm)는
5 %와 9 % 벗어납니다.

## 참고

- **`surface_crack_…`:** F는 K = S √(πa/Q) F의 값이고 Q = 1 + 1.464 (a/c)^1.65입니다. 자유 표면에서 직각의 0.25, 0.5, 0.75, 1배 되는 곳에서
  읽었습니다. 저자들이 준 표면의 값은 뺐습니다. [그곳의 K에는 뜻이 없기](mechanics_crack3d.md#결과) 때문입니다.
- **`peeled_beam`:** 너비의 절반을 풉니다. 팔 하나가 4.851, 5.008, 6.746, 6.973, 8.928, 9.126 mm 벌어졌을 때 팔에 걸리는 힘입니다. 하중은 팔 끝면에 퍼지고 먼 끝은 면
  전체를 잡습니다. 기준 풀이는 모서리에 하중을 줍니다. 설명서의 파괴 에너지는 0.9 N/mm인데 문서에는 1.8을 적었습니다. 설명서의
  입력이 절반 모델에 0.9를 그대로 주므로 계면 전체로는 두 배입니다.
- **`tensioned_microbeam`:** 너비의 절반이라 옆으로 흔들리는 모드가 없습니다. 다른 행은 견인력을 바꿔 구하고, 0 MPa에서는 대신 0인
  `body_force_density`를 주십시오. **`plate_shear_buckling`**의 a/b = 2.5는 `xmax`를 500 mm로 바꾼 것입니다. 그 −0.5 %는 대부분
  기준값에서 옵니다. 논문은 급수를 열 항만 썼고, 같은 식을 많은 항으로 풀면 6.033과 6.255입니다.
- **`slot_conductor`:** 홈을 둘러싼 철은 빈 영역입니다. 그 경계는 자연 경계라 자기장이 직각으로 만납니다.
- **`graphite_crucible`:** 튜토리얼의 본문과 파일이 서로 다른 전류와 주파수를 줍니다. 네 조합을 우리 코드로 따로 풀어 보니
  2.5·10⁵ A/m², 50 kHz만 18.9 W가 되어 그 값을 썼습니다. 코일의 길이도 본문은 8 cm, 파일은 12 cm이고 문서는 12 cm를
  씁니다. 같은 전류 밀도에서 8 cm로 하면 10.6 W가 됩니다. 튜토리얼에 온도가 없어 열량만 비교했습니다.
- **`peltier_pulse`:** 다리 하나와, 구리 박의 절반을 부피가 같은 층으로 바꾼 것입니다. **정상 온도 −63 °C는 독립한 비교가 아닙니다.**
  안내서가 제벡 계수를 측정한 정상 온도에 맞춰 조정했고 문서가 그 계수를 씁니다. 펄스의 최저와 최고 온도, 그 시각은 맞춘 값이 아닙니다.
- **`moisture_plate`:** 남은 차이는 메시가 아니라 시간 간격에서 옵니다. 고운 메시에서 간격을 18000초에서 4500초로 줄이면 −0.13 %가
  −0.003 %로 줄어듭니다. 비율 0.8628은 Crank의 식에서 구한 값이고 설명서에 인쇄된 값이 아닙니다.
- **`settling_spheres`:** 차이는 시간 간격이 아니라 Schiller와 Naumann의 항력 법칙에서 옵니다. 허용 범위를 정할 때 이미 알고 있었습니다. 측정 논문은 읽지
  못했습니다. 실행하면 부가 질량을 넣지 않았다고 경고하는데, 일정한 침강 속도에는 영향이 없습니다.
- **`ball_lens`:** 법선은 메시에서 보간합니다. 이런 공의 초점 거리 오차는 조금 더 성긴 메시에서 0.4~0.6 %로 [전에 측정했고](tracing3d.md#검증),
  이것도 알고 정했습니다. 둥근 관 렌즈와 평볼록 렌즈는 문서로 쓸 수 없습니다. 문서의 [곡면 형상](geometry_engine3d.md)에 들어 있지 않습니다.

출처가 다른 문헌을 인용한 경우 우리가 읽은 것은 인용한 쪽뿐입니다. 표나 그림은 옮기지 않았습니다. `tests/simcase/test_verification_documents.py`는 들어 있는
그대로의 문서를 더 넓은 범위로 확인하며, 가장 오래 걸리는 `peeled_beam`과 `surface_crack_semi_ellipse`에는 `slow` 표시가 있습니다.
