# Fixed

## English

- `simcase`: **a failed `species.transport2d` solve names the side the flow enters without an inlet value.** With a channel reactor's inlet velocity reversed, the fluid entered through a side without a concentration, and the run ended in `E-DOMAIN` with the advice to refine or use `"supg"` (already on). The refusal now names that side and its species and says what to give there. [species.transport2d](docs/packages/simcase/species_transport2d.md).

## 한국어

- `simcase`: **실패한 `species.transport2d` 풀이가 유입 값 없이 유동이 들어오는 변을 알립니다.** 채널 반응기의 입구 속도를 뒤집으면 유체가 농도가 없는 변으로 들어오고, 실행은 세분하거나 `"supg"`(이미 켜짐)를 쓰라는 조언과 함께 `E-DOMAIN`으로 끝났습니다. 이제 거부 메시지가 그 변과 화학종, 그곳에 줄 값을 알립니다. [species.transport2d](packages/simcase/species_transport2d.md).
