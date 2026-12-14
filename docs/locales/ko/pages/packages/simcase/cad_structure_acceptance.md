# CAD 선형 구조와 열응력 수용 기준(사전 등록)

[English](../../../../../packages/simcase/cad_structure_acceptance.md) | **한국어**

[CAD 과도 열과 줄 발열 수용 기준](cad_physics_acceptance.md) · [검증](../../validation/index.md)

## 상태와 범위

이 페이지는 Studio CAD 6단계의 두 번째 부분(6b)의 수용 기준과 사례 코퍼스를 정한다: CAD 모델의 정적 선형 탄성과 열 풀이 온도의
열응력을, 계약 버전 10의 재료, 면 선택, 메시, 연구로, 계약 버전 11 초안(`claude/cad6b-contract` `7df81330c`)대로. 매개변수
연구와 내보내기(6c)는 범위 밖이다.

코퍼스는 2026-12-13에 6b단계 코드가 나오기 전에 등록했다. 기대값은 뒤에 약하게 하지 않는다.
[`tests/simcase/cad_structure_cases.json`](../../../../../../tests/simcase/cad_structure_cases.json)이고 사례 22개다. 사례는 실행기가
Studio의 연구 실행으로 돌려 통과할 때까지 **등록**이고, 그 뒤 **연결**이다(연결 21개, 등록 1개). 닫힌 형식은
[`tests/simcase/cad_structure_oracle.py`](../../../../../../tests/simcase/cad_structure_oracle.py)이고,
[`test_cad_structure_corpus.py`](../../../../../../tests/simcase/test_cad_structure_corpus.py)가 등록한 값, 목표, 한도를 모두 그것과
2차 참조로 다시 계산하며, [`test_cad_structure_reference.py`](../../../../../../tests/simcase/test_cad_structure_reference.py)가
독립 해석기를 닫힌 형식과 맞춰 본다.

## 독립 값

- **P1에 정확.** 대칭 평면 셋의 인장 막대, 전단과 지정 오프셋이 있는 패치 시험, 자유 가열 막대와 양 끝을 잡고 가열한 막대,
  서로를 향해 가열한 떨어진 두 블록: 선형 변위 장과 상수 응력으로 P1이 어느 메시에서나 담으므로 1e-9 상대.
- **이산 항등식.** 옆을 잡고 6a 평판의 과도 온도로 하중을 건 평판: 자유 면은 이산 열 Q에 대해 P1에서 정확히
  α(1 + ν)/(1 − ν)·Q/(ρcA) 움직이고, 급수 대비로는 한도 안.
- **닫힌 형식으로 수렴.** 열린 끝의 Lamé 두꺼운 원통(3차원에서 정확), ν = 0.3과 P1이 잠기는 ν = 0.49.
- **수렴한 2차 값.** P1은 굽힘에 뻣뻣하고 비정렬 메시의 점 응력은 단조 수렴하지 않으므로, 외팔보, 그 대칭 반쪽, 바이메탈 띠는
  같은 3차원 문제의 독립 P2 해의 극한으로 잡는다([`cad_structure_values.py`](../../../../../../tests/simcase/cad_structure_values.py):
  외팔보 -0.200194 mm, 차수 1.608; 바이메탈
  -0.692144 mm, 차수 1.451). Timoshenko 보와 바이메탈 식을 옆에 보이고, 구멍
  뚫린 판은 P2 유연도로 잡으며 Heywood 인자는 P2 최대 응력에서 확인한다.
- **한도**는 경로 자신의 메시(6b가 유지하는 `claude/cad6a-solve-2` `dd76f3a9c`의 메시)에서 독립 참조로: 예측한 가장 고운 오차의
  두 배 더하기 목표의 불확실성, 차수 1.5 이상, 경로를 돌리기 전에 정한다.
- **경로 자신의 메시에서 독립 해석기**(IV2): [`cad_structure_reference.py`](../../../../../../tests/simcase/cad_structure_reference.py),
  numpy와 scipy만, P1과 P2 사면체, 계약 버전 11대로 사면체 평균 온도의 열 변형.
- **거부**(11절): 지지 없음, 자유 강체 운동과 그 이름, 곡면이나 기운 평면의 대칭 면, 빠진 탄성 성질, 만나서 어긋나는 지지.

RF8(정확한 일이 0인, 강체로 옮긴 떨어진 몸체)은 마땅히 줄 결과로 등록한다; 계약 버전 11 14절의 반올림 바닥이 정해질 때까지
경로가 이를 거부하므로 그 전에는 연결하지 않는다.

## 재료

모든 사례는 young_modulus 2e11 Pa, poisson_ratio 0.3(EL6: 0.49), thermal_expansion 1.2e-5 1/K(TE4: 1e-5와 2e-5), 그리고 6a의
열 성질(k = 10 W/(m K), 밀도 2000 kg/m³, 비열 500 J/(kg K))을 쓴다.

**기준.**

1. CAD 모델의 선형 탄성이 닫힌 형식을 만족한다: P1이 해를 담는 곳에서는 정확히(1e-9), 그 밖에서는 P1의 차수로.
2. 지지(fixed, displacement, symmetry)와 하중(pressure, force)이 계약대로 작용하고 반력, 하중, 힘 수지, 일이 맞는다.
3. 열 풀이(정상 또는 과도)의 온도가 구조에 하중을 건다: 자유 팽창은 응력이 없고 막힌 팽창은 −EαΔT를 준다.
4. P1이 뻣뻣한 곳(굽힘, 구멍)에서는 독립적으로 수렴한 2차 값으로 수렴하고, 그 값은 보 이론과 Heywood 인자 옆에 선다.
5. 풀 수 없는 모델은 계약의 코드와 params로 거부된다.
6. 떨어진 몸체는 하중을 전하지 않고 기록이 겹침을 보고한다.
7. 탄성 성질을 바꾸면 결과가 history가 되고 다시 풀면 바뀐 것을 따른다.
8. 경로 자신의 메시에서 독립 해석기가 같은 이산 해를 준다.

## 사례

| ID | 상태 | 제목 | 기대 |
|---|---|---|---|
| EL1 | 연결 | 인장 막대: 늘음 FL/(EA), 모든 절점 정확 | 20 × 10 × 5 mm 판(E 2e11 Pa, ν 0.3)을 x = 0(side/left), y = 0(side/bottom), z = 0(start) 평면에서 대칭 조건으로 법선 방향만 잡고 x = 20 mm(side/right)에 fx = 10 kN: 단축 응력 F/A = 200 MPa, u = (F/(EA))(x, −νy, −νz)로 P1이 어느 메시에서나 정확히 담는다. h = 2 mm에서: 모든 절점 변위는 가장 큰 값의 1e-9 안; 하중 면의 평균 x 변위 FL/(EA) = 0.02 mm(1e-9 상대); 모든 사면체의 주응력(200 MPa, 0, 0)과 von Mises 200 MPa는 200 MPa의 1e-9 안; side/left 반력 (−10 kN, 0, 0)과 side/right 하중(10 kN, 0, 0)은 10 kN의 1e-9 안; 하중 일 Fδ = 200 mJ와 변형 에너지 100 mJ(1e-9 상대). 계약 버전 11 10절의 수지와 일 검사는 이 코퍼스의 모든 실행에서 성립한다. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 모든 절점은 가장 큰 변위의 3.0e-15 안(한도 1e-9), 면 평균은 1.2e-15 상대 안, 주응력과 von Mises는 200 MPa와 3.2e-6 Pa 안(한도 0.2 Pa), 반력은 9.1e-12 N, 하중은 정확히(한도 1e-5 N), 하중 일과 변형 에너지는 1.1e-15, 2.4e-15 상대 안. |
| EL2 | 연결 | 패치 시험: 전단과 지정 오프셋이 있는 선형 장, 내부까지 정확 | 판에 선형 장 u = (d0 + a x, g x, c z), d0 = 0.001 mm, a = 2e-4, g = 3e-4, c = −1e-4(변형률 a, c와 xy 공학 전단 g): 응력은 상수 σ_xx = λ(a + c) + 2μa, σ_yy = λ(a + c), σ_zz = λ(a + c) + 2μc, σ_xy = μg(patch_stress). 경계는 조건 종류마다 이를 잡는다: side/left는 변위 조건 dx = 0.001 mm, dy = 0(dz 자유, 그 견인력 σ_xz = 0), start는 대칭 조건(dz = 0, 접선 견인력 0), side/right, side/bottom, side/top, end는 응력의 견인력 × 면 넓이와 같은 힘 조건(patch_traction_force). P1은 선형 장을 정확히 재현한다: h = 1 mm에서 모든 절점은 가장 큰 변위의 1e-9 안, 모든 사면체의 주응력과 von Mises는 가장 큰 응력 성분의 1e-9 안. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 모든 절점은 가장 큰 변위의 6.3e-14 안(한도 1e-9), 주응력은 3.3e-6 Pa, von Mises는 2.4e-6 Pa 안(한도 0.042, 0.057 Pa). |
| TE1 | 연결 | 자유 가열 막대는 응력 없이 αΔTL 늘어난다 | 판(α 1.2e-5 1/K)의 side/top을 400 K로 고정하고 나머지 면은 단열해 정상 온도가 어디서나 400 K; reference_kelvin 300 K인 thermo_structural 연구, EL1의 세 대칭 평면, 하중 없음: 자유롭게 늘어나 u = αΔT(x, y, z), ΔT = 100 K, 응력이 없다. h = 2 mm에서 모든 절점은 가장 큰 변위의 1e-9 안; side/right 평균 x 변위 αΔTL = 0.024 mm(1e-9 상대); 모든 사면체의 von Mises는 1e-9 EαΔT(0.24 Pa) 이하; side/left 반력은 EαΔTA(12 kN)의 1e-9 안; load_time_s는 null(정상 열 풀이). 일과 힘 검사는 열 하중 척도로 통과한다(계약 버전 11 10절). 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 모든 절점은 가장 큰 변위의 3.0e-15 안, 면 평균은 8.7e-16 상대 안, von Mises는 3.9e-6 Pa 이하(한도 0.24 Pa), 반력은 2.5e-12 N 안(한도 1.2e-5 N), load_time_s는 null. |
| TE2 | 연결 | 양 끝을 잡고 가열한 막대: σ = −EαΔT | EL1의 지지에 side/right 대칭 조건(x = 20 mm도 법선 고정)을 더하고 TE1처럼 가열: 막대가 늘어날 수 없어 σ_xx = −EαΔT = −240 MPa, σ_yy = σ_zz = 0, 옆으로는 자유롭게 넓어져 u = (0, α(1 + ν)ΔT y, α(1 + ν)ΔT z)(clamped_thermal_field), P1에서 정확. h = 2 mm에서: 모든 절점은 가장 큰 변위의 1e-9 안; 모든 사면체의 주응력(0, 0, −240 MPa)은 240 MPa의 1e-9 안; side/right 반력(−12 kN, 0, 0)과 side/left 반력(12 kN, 0, 0), 양 끝을 미는 EαΔTA는 12 kN의 1e-9 안. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 모든 절점은 가장 큰 변위의 2.4e-15 안, 주응력은 (0, 0, −240 MPa)와 3.0e-6 Pa 안(한도 0.24 Pa), 반력은 −12, 12 kN과 1.8e-12, 5.5e-12 N 안(한도 1.2e-5 N). |
| TE3 | 연결 | 떨어진 두 블록을 가열하면 응력 없이 2αΔTt 겹친다 | 쌓은 두 20 × 10 × 5 mm 판(body3 아래, body7 위, 200 mm²에서 닿음)에 떨어짐을 기록한 접촉 항목: 둘 사이에 하중이 전달되지 않는다(이 버전에 접촉 없음). 각각 z 방향 바깥면(body3 start z = 0, body7 end z = 10 mm)과 x = 0, y = 0 면에서 법선을 잡고, 둘 다 x = 20 mm 면을 400 K로 고정(떨어진 접촉은 열을 전하지 않고 각 몸체는 400 K로 균일); 기준 300 K. 각 블록은 서로를 향해 αΔTt = 0.006 mm 자란다: overlaps['~body3|body7'].max_overlap_mm 0.012 mm(1e-9 상대), 응력 없음(von Mises 1e-9 EαΔT 이하). 일 척도가 0이 아니도록 C 트랙의 제안대로 열 하중으로 만들었다(RF8 참조). 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 겹침은 0.012 mm와 1.3e-15 상대 안, von Mises는 4.0e-6 Pa 이하(한도 0.24 Pa). |
| EL3 | 연결 | 외팔보 끝 처짐은 2차 극한으로 수렴한다 | 100 × 10 × 10 mm 보(x가 길이), side/left fixed, side/right에 −y로 100 N. P1은 굽힘에 뻣뻣하므로 목표는 같은 3차원 문제의 수렴한 2차 해다(cad_structure_values.py: 10n × n × n 칸 정렬 메시의 P2, n = 2, 4, 6, 8, 넓이 가중 평균 끝 변위 -0.199321, -0.199933, -0.200058, -0.200108 mm를 마지막 세 수준의 차수 1.608로 외삽: -0.200194 mm, 가장 고운 수준과의 거리의 절반 0.021%만큼 불확실). 전단 보정(5/6)이 있는 Timoshenko 보는 -0.201560 mm; 극한은 그 0.9932배(고정단이 단면의 푸아송 수축을 잡는데 보 이론은 이를 뺀다). h = 4, 2, 1 mm로: side/right의 넓이 가중 평균 y 변위; 극한 대비 오차가 줄고 2와 1 mm 사이 차수 1.5 이상, 1 mm에서 4.76% 안(독립 참조가 경로 메시에서 예측한 오차의 두 배 더하기 극한의 불확실성). claude/cad6a-solve-2 dd76f3a9c의 경로 메시에서 예측: -0.159499, -0.183786, -0.195455 mm, 오차 20.33%, 8.20%, 2.37%, 차수 1.792. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): h = 4, 2, 1 mm에서 −0.159499, −0.183786, −0.195455 mm, 오차 20.33%, 8.20%, 2.37%(한도 4.76%), 차수 1.792, 예측대로. |
| EL4 | 연결 | 외팔보의 대칭 반쪽은 전체의 극한으로 수렴한다 | EL3의 보를 중간 평면 z = 5 mm에서 자른 100 × 10 × 5 mm 반쪽, side/left fixed, end(z = 5 mm)에 대칭 조건(fixed 면과 만나며 일치), 하중 절반(−y로 50 N). 반쪽은 전체처럼 거동해야 한다: 같은 목표 -0.200194 mm와 EL3의 같은 기준을 h = 4, 2, 1 mm에서, 1 mm에서 4.61% 안. 경로 메시 예측: -0.167771, -0.186528, -0.195602 mm, 오차 16.20%, 6.83%, 2.29%, 차수 1.573. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): −0.167771, −0.186528, −0.195602 mm, 오차 16.20%, 6.83%, 2.29%(한도 4.61%), 차수 1.573, 예측대로. |
| EL5 | 연결 | 내압 받는 두꺼운 원통은 Lamé로 수렴한다 | 관의 4분의 1(안 반지름 a = 10 mm, 바깥 b = 15 mm, y로 8 mm; 90도 회전), 두 자른 평면(start z = 0, end x = 0)과 side/bottom(y = 0)에서 법선 고정, 윗면 자유(열린 끝: 축 응력 0, 축 변형률 상수라 Lamé 평면 응력 장이 3차원에서 정확), side/inner에 100 MPa, E 2e11 Pa, ν 0.3: u_r(a) = ((1 − ν)A a + (1 + ν)B/a)/E = 0.0145000 mm(lame_radial_displacement). h = 2, 1, 0.5 mm로: side/inner 절점의 y축 둘레 반지름 변위 평균과 모든 절점 반지름 변위의 u_r(r) 대비 최대 오차; 오차(u_r(a) 대비)가 줄고 1과 0.5 mm 사이 차수 1.5 이상, 0.5 mm에서 평균은 0.301%, 최대는 0.623% 안(예측의 두 배). 내접 메시의 현도 오차에 들어간다. dd76f3a9c 경로 메시 예측: 평균 오차 2.36%, 0.60%, 0.15%(차수 1.996), 최대 4.03%, 1.25%, 0.31%(차수 2.005). 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 평균 오차 2.356%, 0.601%, 0.151%(한도 0.301%), 차수 1.996; 최대 오차 4.03%, 1.25%, 0.312%(한도 0.623%), 차수 2.005. |
| EL6 | 연결 | 푸아송비 0.49의 Lamé는 P1의 체적 잠김을 기록한다 | 관의 4분의 1(안 반지름 a = 10 mm, 바깥 b = 15 mm, y로 8 mm; 90도 회전), 두 자른 평면(start z = 0, end x = 0)과 side/bottom(y = 0)에서 법선 고정, 윗면 자유(열린 끝: 축 응력 0, 축 변형률 상수라 Lamé 평면 응력 장이 3차원에서 정확), side/inner에 100 MPa, E 2e11 Pa, ν 0.49: u_r(a) = ((1 − ν)A a + (1 + ν)B/a)/E = 0.0154500 mm(lame_radial_displacement). h = 2, 1, 0.5 mm로: side/inner 절점의 y축 둘레 반지름 변위 평균과 모든 절점 반지름 변위의 u_r(r) 대비 최대 오차; 오차(u_r(a) 대비)가 줄고 1과 0.5 mm 사이 차수 1.5 이상, 0.5 mm에서 평균은 2.016%, 최대는 4.439% 안(예측의 두 배). 내접 메시의 현도 오차에 들어간다. dd76f3a9c 경로 메시 예측: 평균 오차 9.19%, 3.26%, 1.01%(차수 1.694), 최대 15.00%, 6.64%, 2.22%(차수 1.582). ν = 0.49에서는 부피가 거의 변하지 않아 P1 사면체가 잠긴다: 예측 오차는 같은 메시에서 EL5의 약 4–7배; 이 사례는 그것을 자체 한도로 기록한다. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 평균 오차 9.19%, 3.26%, 1.008%(한도 2.016%), 차수 1.694; 최대 오차 15.0%, 6.64%, 2.219%(한도 4.439%), 차수 1.582. |
| EL7 | 연결 | 구멍 뚫린 판: 2차 해의 Heywood 인자, P1 유연도 수렴 | 가운데 지름 8 mm 구멍(d/W = 0.4)이 있는 40 × 20 × 2 mm 판의 4분의 1을 원점에 반지름 4 mm 4분의 1 구멍이 있는 20 × 10 × 1 mm로 모델링, x = 0, y = 0, 중간 평면 z = 0에서 법선 고정, x = 20 mm에서 100 MPa로 당김(10 mm²에 1 kN). Heywood의 유한 폭 인자 (2 + (1 − d/W)³)/(1 − d/W) = 3.6933(총 응력 기준, heywood_gross_factor)는 평면 응력 맞춤식이다; dd76f3a9c 경로 메시에서 독립 참조의 2차 해는 h = 1, 0.5 mm에서 최대 주응력 3.7700, 3.7098 × 100 MPa로 그와 +0.45% 차이. 비정렬 메시의 한 점에서 P1 사면체 상수 응력은 단조 수렴하지 않으므로(경로 메시의 최대 사면체 값은 h = 1, 0.5, 0.25 mm에서 4.182, 4.079, 4.001 × 100 MPa) 경로는 구멍이 지배하는 수렴량, 유연도로 잡는다: h = 1, 0.5, 0.25 mm에서 side/right의 넓이 가중 평균 x 변위, 연속 차분 차수 1.5 이상, 0.25 mm에서 2차 값 0.0123003 mm(h = 0.5 mm; h = 1 mm에서 0.093% 움직였고 한도는 이를 예측 오차의 두 배에 더한다)의 0.173% 안. 경로 메시 예측: 0.0122091, 0.0122770, 0.0122954 mm, 차수 1.887, 가장 고운 오차 0.040%. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 0.0122091, 0.0122770, 0.0122954 mm, 연속 차분 차수 1.887, 가장 고운 수준은 2차 값과 0.040%(한도 0.173%). |
| TE4 | 연결 | 바이메탈 띠는 팽창이 작은 쪽으로 휜다: Timoshenko 옆의 2차 극한 | 접합한 두 60 × 10 × 2 mm 띠(아래 body3 α 1e-5 1/K, 위 body7 2e-5; 둘 다 E 2e11 Pa, ν 0.3), x = 0에서 함께 고정(fixed), x = 60 mm 면을 400 K로 잡고 나머지 면 단열(균일 400 K), 기준 300 K: 띠가 아래로 휜다. Timoshenko 바이메탈 곡률(timoshenko_bimetal_curvature, 같은 층)은 0.3750 1/m, 자유롭게 휘는 띠의 끝 처짐 κL²/2 = -0.675000 mm; 고정되고 폭 10 mm인 3차원 띠는 P2로(cad_structure_values.py: 15n × 2n × 2n 칸 정렬 메시, n = 1, 2, 3, 4, 5, -0.700870, -0.695565, -0.694072, -0.693413, -0.693062 mm, 차수 1.451) -0.692144 mm로 수렴, 보 값의 1.0254배(폭이 판의 1/(1 − ν)를 일부 받는다), 0.066% 불확실. h = 2, 1, 0.5 mm로: 두 x = 60 mm 면의 넓이 가중 평균 z 변위; 극한 대비 오차가 줄고 1과 0.5 mm 사이 차수 1.5 이상, 0.5 mm에서 5.33% 안. dd76f3a9c 경로 메시 예측: -0.475493, -0.621550, -0.673913 mm, 오차 31.30%, 10.20%, 2.63%, 차수 1.953. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): −0.475493, −0.621550, −0.673913 mm, 오차 31.30%, 10.20%, 2.63%(한도 5.33%), 차수 1.953, 이 컨테이너에서 h = 0.5 mm 메시는 예측대로(절점 24,298). *메모:* C 트랙이 6b 경로(claude/cad6b-solve 343f86d96, 2026-12-13)에서 잼: h = 2, 1 mm에서 값은 예측과 인쇄 자리수까지 같다; h = 0.5 mm에서 C 컨테이너는 같은 PLC, 메시 키, 커널 바이너리(sha256 400c9e5d…)로 절점 24,309, 사면체 112,414(예측 24,298, 112,363)를 메시해 −0.673946 mm(예측 −0.673913 mm, 상대 4.9e-5); 어느 쪽이든 극한과 2.63%. CPU가 다른 컨테이너에서 메시가 다를 수 있다(C가 스레드, numpy SIMD, glibc 기능은 배제); 원인은 열린 항목. 한도는 바뀌지 않는다. |
| TE5 | 연결 | 6a 평판의 과도 온도가 옆을 잡은 평판에 하중을 건다 | TH1d의 평판과 열(판을 300 K에서, start를 t0부터 400 K로 고정, 나머지 면 단열; 1.25 s까지 100 걸음 transient_heat, 버전 10 시작)을 thermo_structural 연구의 heat로 지정, 기준 300 K, 판의 네 옆면과 start에서 법선 고정, end 자유. 그러면 ε_xx = ε_yy = 0, σ_zz = 0이라 자유 면은 α(1 + ν)/(1 − ν)·Q/(ρcA) 움직인다(slab_end_displacement), Q는 300 K 이후 들어온 열. P1에서 이는 이산 Q에 대해 정확하다: ε_xx와 ε_yy의 적분은 0(u_x, u_y가 그에 수직인 면에서 0), 장 (0, 0, z)의 가상 일이 σ_zz 적분 = 0을 주고, 사면체 평균 열 변형은 일관 열로 적분된다. h = 1, 0.5 mm에서: end의 넓이 가중 평균 z 변위는 α(1 + ν)/(1 − ν)·Q_h/(ρcA)와 1e-9 상대 안, Q_h는 기록의 열 값 stored_j(1.25 s) − ρc T0 V_h(6a 정의); 급수(0.0085126 mm, Q = 76.3950 J) 대비 1.152% 안(큰 예측 오차의 두 배); load_time_s 1.25. dd76f3a9c 경로 메시 예측: 0.0085616, 0.0085092 mm, 오차 0.58%, 0.04%(항등식은 2e-16). 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 항등식은 h = 1, 0.5 mm에서 2.0e-16, 1.4e-15 상대 안(한도 1e-9); 급수 대비 0.576%, 0.040%(한도 1.152%); load_time_s 1.25. |
| IV2 | 연결 | 경로 자신의 메시에서 독립 탄성 해석기가 같은 변위를 준다 | 이름 붙은 사례의 실행마다 기록의 메시(field nodes_m, tetrahedra, regions, boundary_faces)를 cad_structure_reference.py(numpy와 scipy만, P1, 사면체 절점 온도 평균의 열 변형, 면 절점의 지지, 균일 견인력; 검사하는 해석기를 하나도 가져오지 않음)가 사례의 조건과, thermo_structural이면 기록 자신의 온도장으로 다시 푼다: 모든 절점 변위는 가장 큰 값의 1e-9 안, 모든 사면체 von Mises는 가장 큰 값의 1e-9 안. 같은 이산 문제를 두 번 푼다: CAD 경로가 모델의 재료, 면, 지지, 하중, 온도를 해석기에 넘기는지 확인한다. 참조는 경로 연결 전에 쓰고 닫힌 형식으로 확인한다. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 변위는 가장 큰 값의 4.3e-14(EL2), 2.4e-15(TE2), 3.4e-12(EL3), 2.2e-14(EL5), 8.1e-12(TE4), 3.2e-15(TE5) 안, von Mises는 3.2e-14, 7.6e-15, 4.1e-12, 1.6e-14, 2.1e-12, 6.0e-15 안(한도 1e-9). |
| RS1 | 연결 | young_modulus를 바꾸면 기록이 history가 되고 다시 풀면 강성이 반 | EL1을 돌린 뒤 재료의 young_modulus를 1e11 Pa로: 바뀐 문서에 대해 첫 기록은 history(구조 연구는 탄성 성질을 읽는다, 계약 버전 11 10절), 메시 키는 그대로(형상이 그대로), 다시 푼 늘음은 첫 값의 두 배 0.04 mm(1e-9 상대). 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): 첫 늘음은 0.02 mm와 1.2e-15 상대 안; 바꾼 뒤 첫 기록은 history, 메시 키는 그대로; 다시 푼 늘음은 0.04 mm와 1.2e-15 상대 안. |
| RF1 | 연결 | 지지 없는 몸체는 거부된다: CAD_STRUCTURE_ANCHOR none | 지지 없이 side/right에 하중만 건 판: CAD_STRUCTURE_ANCHOR, params {reason: none, bodies: [body3]}, free 없음으로 거부(계약 버전 11 9절 5단계). 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): CAD_STRUCTURE_ANCHOR {reason: none, bodies: [body3]}로 거부. |
| RF2 | 연결 | 대칭 평면 하나는 이동 둘과 회전 하나를 남긴다: CAD_STRUCTURE_ANCHOR rigid | start(z = 0)의 대칭 조건만으로 잡고 end에서 z로 당긴 판: 지지가 tz, rx, ry를 잡으므로 탄성 풀이가 CAD_STRUCTURE_ANCHOR, params reason rigid, bodies [body3], free(9절의 행 사다리꼴 영공간)로 거부한다: x 방향 이동, y 방향 이동, 부품 중심 (10, 5, 2.5) mm를 지나는 z축 회전(point_mm은 1e-6 mm 안). 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): CAD_STRUCTURE_ANCHOR reason rigid, bodies [body3], free [x 이동, y 이동, z 회전], point_mm (10, 5, 2.5) 9e-15 mm 안(한도 1e-6 mm)으로 거부. |
| RF3 | 연결 | 곡면의 대칭 조건은 거부된다: not_planar | 4분의 1 관의 원통 안쪽 면에 대칭 조건: CAD_CONDITION_SYMMETRY, params {face: body3/revolve2/sketch1/side/inner, reason: not_planar}로 거부(9절 6단계; 그 면이 지지이므로 5단계는 통과). 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): CAD_CONDITION_SYMMETRY {face: body3/revolve2/sketch1/side/inner, reason: not_planar}로 거부. |
| RF4 | 연결 | 기운 평면의 대칭 조건은 거부된다: not_axis_aligned | x축 둘레로 30도 기운 작업 평면에 그려 돌출한 20 × 10 × 5 mm 상자, 평면 start 덮개(법선 (0, −0.5, 0.866))에 대칭 조건: CAD_CONDITION_SYMMETRY, params {face: body4/extrude3/sketch2/start, reason: not_axis_aligned}로 거부. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): CAD_CONDITION_SYMMETRY {face: body4/extrude3/sketch2/start, reason: not_axis_aligned}로 거부. |
| RF5 | 연결 | young_modulus 없는 재료는 구조 연구에서 거부된다 | young_modulus만 없는 재료로 EL1: CAD_MATERIAL_PROPERTY, params {body: body3, material: 그 재료 ID, property: young_modulus}로 거부(9절 4단계). 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): CAD_MATERIAL_PROPERTY {body: body3, material: 사례의 재료, property: young_modulus}로 거부. |
| RF6 | 연결 | thermo_structural 연구는 thermal_expansion이 필요하다 | thermal_expansion 없는 재료로 TE1: CAD_MATERIAL_PROPERTY, params {body: body3, material: 그 재료 ID, property: thermal_expansion}으로 거부. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): CAD_MATERIAL_PROPERTY {body: body3, material: 사례의 재료, property: thermal_expansion}으로 거부. |
| RF7 | 연결 | 만나서 어긋나는 지지는 거부된다: CAD_CONDITION_CONFLICT | side/left는 fixed, side/bottom은 변위 조건 dx = 0.001 mm: 두 면이 모서리 x = y = 0에서 만나 그 절점에 다른 x 변위를 준다: CAD_CONDITION_CONFLICT, params.faces [side/left, side/bottom]로 거부(6절). 만나되 일치하는 지지(fixed와 대칭)는 허용된다: EL4가 그렇다. 연결(2026-12-14, 계약 버전 11 풀이 claude/cad6b-batch b96a8a37d로 경로 실행): CAD_CONDITION_CONFLICT, faces [side/left, side/bottom]로 거부. |
| RF8 | 등록 | 지정 변위로 강체 이동한 떨어진 블록은 겹침을 보고한다 | TE3처럼 떨어진 쌓은 판, body3는 z = 0에서 fixed, body7 윗면(z = 10 mm)은 변위 조건 (0, 0, −0.01 mm)로 움직임: body7이 강체로 내려가 기록에 overlaps['~body3|body7'].max_overlap_mm 0.01 mm(1e-9 상대)와 응력 없음(von Mises 1e-9 E·0.01/10 이하). *메모:* 계약 버전 11 14절(열린 항목, 28223bf2): 이 해의 정확한 일은 0이라 10절의 상대 수지·일 검사가 반올림만으로 CAD_STRUCTURE balance로 거부한다(C 트랙이 이런 실행에서 error_rel 1.0을 잼). 반올림 바닥이 정해질 때까지. 마땅히 줄 정상 결과로 등록하며 그 결정 전에는 연결하지 않고, 결정으로 값이 바뀌지도 않는다. |
