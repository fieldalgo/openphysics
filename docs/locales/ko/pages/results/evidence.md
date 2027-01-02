# 결과를 어디까지 믿어도 되는지 보기

[English](../../../../results/evidence.md) | **한국어**

[문서 홈](../index.md) · [결과·내보내기·신뢰성](index.md)

`simcase evidence`는 돌린 계산 종류에 대해 알려진 것과 이번 실행이 말한 것을 한곳에 보여 줍니다.

```sh
simcase run model.json -o out/first
simcase evidence out/first                 # 짧게
simcase evidence out/first --checks        # 기록된 모든 검사의 사례, 기준, 측정값
simcase evidence out/first --language ko   # 한국어로
simcase evidence out/first --json          # 모두 JSON으로
simcase evidence model.json                # 아직 돌리지 않은 문서
```

아무것도 풀지 않고, 메시를 만들지 않고, 파일을 쓰지 않습니다. 종료 코드는 0이며, 입력이 `simcase run`이 쓴 폴더도 올바른
형식 0.3 문서도 아니면 2입니다. 다중물리 sweep은 지점 폴더 하나를 줍니다.

## 보여 주는 것

다섯 줄 요약이 먼저 나오고, 그다음은 이 차례입니다.

1. **이 실행의 경고**: 아직 열려 있는 것과, 문서가 까닭을 적고 받아들인 것입니다. 알림은 수와 코드를 보입니다. 할 일은
   [실행에 경고가 나왔을 때](../guide/warnings.md)에 있습니다.
2. **풀이의 보존 잔차**: 이 실행의 불균형과 잔차를 `summary.json`에 있는 자릿수 그대로 보입니다. 다중물리 문서는 연결마다
   넘긴 양의 잔차도 보입니다.
3. **그 종류를 무엇과 견주어 검사했나**: 그 종류의 쪽에 있는 검증 표의 행입니다.
4. **등록했지만 못 맞췄거나 정하지 못한 것**: [정리표](../validation/registered-not-met.md)에서 그 쪽에 속한 항목이고, 뒤에서
   푸는 엔진의 항목은 따로 나눕니다. 쪽이 다른 말로 실패라고 적은 행도 따로 보입니다.
5. **더 읽을 쪽**: 검증과 한계 절, 엔진의 쪽입니다.

## 보여 주지 않는 것

- **당신의 문제를 검사하지 않습니다.** 검사는 거기 적힌 사례에서 잰 것입니다. 당신의 메시, 재료의 비, 형상은 그 밖일 수 있고,
  이 명령은 그것을 판단하지 않습니다.
- **통과한 검사를 세지 않습니다.** 많은 표가 판정 없이 기준과 측정값만 적으므로, 행을 그대로 옮기고 아무것도 더하지 않습니다.
- **잔차가 작다고 오차가 작은 것은 아닙니다.** 이 메시에서 방정식이 풀렸다는 뜻입니다. 메시가 충분히 고운지는
  [두 번째 메시](../validation/convergence.md)로 봅니다.
- 검증 표가 아니라 쪽의 글에 있는 스터디, 곡선, 설명은 옮기지 않습니다. 링크를 따라가십시오.
- 검사는 지금 깔린 simcase의 것입니다. 결과에는 어느 판이 만들었는지 적혀 있지 않습니다.

## 아는 종류

`electric.steady3d`, `thermal.steady3d`, `joule.steady3d`, `mechanics.thermoelastic3d`, `mechanics.elasticity3d`, 그리고 첫째, 둘째,
넷째를 잇는 [3D 성분의 사슬](../packages/simcase/multiphysics_document.md#3d-성분의-같은-사슬)이며,
[온도를 따르는 전도도](../packages/simcase/multiphysics_document.md#온도를-따르는-전도도)의 되먹임도 압니다.
[유체가 식히는 부품](../packages/simcase/multiphysics_document.md#유체가-식히는-부품)에서는
([전류로 뜨거워지는 것](../packages/simcase/multiphysics_document.md#전류로-뜨거워지고-유체가-식히는-부품)과 그 [전도도가 온도를 따르는 것](../packages/simcase/multiphysics_document.md#전도도가-온도를-따르는-식힌-도체)도) 연결과 전류와 구조를 알고, `thermal.conjugate3d` 자체의
자료는 아직 없습니다. [2D의 식힌 부품](../packages/simcase/multiphysics_document.md#2d의-식힌-부품)에서는 연결만 압니다. 한 연결에 대해 적힌 것을 다른 연결에 대해 말하지 않으며, 어느 연결의 것인지 정해지지 않은 글은 그렇다고
표시해 보입니다. 다른 종류는 모두 "아직 근거 자료
없음"이라고 말하며, 이는 맞다는 뜻도 틀리다는 뜻도 아닙니다. 경고는 그대로 보입니다. 이 명령은 Studio가 저장한 기록을 읽지 않으며,
그것에 대해서는 Studio가 같은 내용을 직접 보입니다.

육면체 요소에만 해당하는 항목은 결과가 사면체로 풀렸다고 말하거나 문서가 사면체를 쓸 때 수와 링크만 남기고 줄입니다.
`--checks`로 볼 수 있고, 요소 모양을 알 수 없으면 짧은 출력에도 모두 나옵니다.

## Studio에서

3D 모델 화면과 3D 사슬의 결과에는 닫힌 줄 "이 답을 어디까지 믿어도 되나?"가 있습니다. 열면 요약, 기록된 검사, 못 맞춘 기준, 더 읽을
쪽을 이 명령과 같은 말로, 화면의 언어로 보여 줍니다. 이 실행의 경고와 값은 이미 화면에 있어 되풀이하지 않습니다. 다만 명령이 보이는
잔차가 모든 화면에 있는 것은 아닙니다. 처음 열 때만 서버에 묻고, 실행과 함께 저장되는 것은 없습니다.

## Python에서

```python
from simcase.result_evidence import evidence, render_text

found = evidence("out/first", language="en")      # JSON data; the same as --json
found["diagnostics"]["open"]                      # the warnings that nobody accepted
found["physics"][0]["balances"]                   # [{"name": ..., "saved": {"value": ..., "unit": ...}}, ...]
print(render_text(found, checks=True))
```

자기 경고와 함께 결과를 보이는 프로그램은 종류만으로 물을 수 있습니다:
`simcase.evidence_of_types({"heat": "thermal.steady3d"}, shape="tetrahedra", language="en")`. Studio가 이렇게 합니다.

읽지 못하는 입력은 `EvidenceError`(`ValueError`의 하나)가 알려 줍니다.

## 자료가 오는 곳

검사는 `tools/result_evidence.py`가 문서에서 패키지로 옮깁니다. 다시 손으로 적지 않으며, 둘이 다르면 CI가 실패합니다.
[문서 지도](../development/documentation.md#결과의-근거-자료)를 보십시오.
