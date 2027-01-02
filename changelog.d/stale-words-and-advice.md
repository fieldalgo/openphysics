# Changed

## English

- Warnings say what helps, and say it readably. When each is given and every result are unchanged. `W-P1-LOCKING` of the structure of a steady multiphysics document now advises `element_order` 2, which that entry takes; a transient study, which refuses it, is still advised smaller elements. `W-FIELD-RESOLUTION` names two parts that meet at a point or along an edge only: there smaller elements bring the error down slowly or not at all. `W-INLET-TEMPERATURE` gives watts where the run has hardly any other heat to compare with (it said "1.8e+295 %"), and says that it is rounding where the temperature is the same everywhere. `W-CONTACT-WITHOUT-AREA` of a steady 3D current says how much of a terminal's current goes over the contact when that is a tenth or less, and that the currents are off by no more than about that share. On 40 new bars the error was at most a tenth of the share.
- The pages no longer say that features are missing which exist: about ninety passages on couplings, Studio, export and the engines. The [capability table](docs/capabilities.md) now counts 118 of 152 capabilities with a JSON document, not 112: circuits with eddy currents and machines, core loss, hexahedra and solutes in soils had been marked "Python only".

## 한국어

- 경고가 도움이 되는 조언을 읽을 수 있게 말합니다. 경고가 나는 조건과 모든 결과는 그대로입니다. 정상 다중물리 문서의 구조에 대한 `W-P1-LOCKING`은 이제 그 항목이 받는 `element_order` 2를 권합니다. 그것을 거부하는 과도 연구에는 지금처럼 더 작은 요소를 권합니다. `W-FIELD-RESOLUTION`은 점이나 모서리로만 닿은 두 부분의 이름을 말합니다. 그런 곳의 오차는 요소를 줄여도 느리게 줄거나 줄지 않습니다. `W-INLET-TEMPERATURE`는 견줄 다른 열이 거의 없으면 와트로 말하고("1.8e+295 %"라고 했음), 온도가 어디서나 같으면 반올림 오차라고 말합니다. 정상 3D 전류의 `W-CONTACT-WITHOUT-AREA`는 접촉을 지나는 전류가 단자 전류의 10분의 1 이하이면 그 몫과, 전류가 그 몫보다 더 벗어나지 않는다는 것을 말합니다. 새로 만든 막대 40개에서 오차는 그 몫의 10분의 1 이하였습니다.
- 있는 기능을 없다고 적은 글을 고쳤습니다. 결합, Studio, 내보내기, 엔진에 관한 아흔 곳쯤입니다. [기능 표](capabilities.md)에서 JSON 문서가 있는 기능은 152개 가운데 112개가 아니라 118개입니다. 와전류와 회전기의 회로, 철손, 육면체, 토양의 용질이 "Python 전용"으로 잘못 적혀 있었습니다.
