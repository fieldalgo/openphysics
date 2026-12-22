# Fixed

## English

- `galerkin.electrochemistry`: **boundary currents and species rates at shared corner nodes.**
  - **What was wrong.** A node where two constrained tags meet had each row's residual split among all of them. The current then lost a concentration tag's share: in the supporting-electrolyte mode a prescribed-concentration tag meeting a potential tag gave a 12.5 % imbalance in the reported case. A species rate could be credited to a tag that does not prescribe that species.
  - **What changed.** Each row is now shared only among the tags that prescribe it. The potential row goes to the potential tags, and each species row to the bulk tags and the concentration tags naming it. With Nernst–Planck, the eliminated species is shared among the bulk and prescribed-potential tags.
  - **Zero entries.** A bulk or concentration tag that does not prescribe the potential reports a current of 0, and a tag reports 0 for a species it does not prescribe.
  - **Test.** `tests/galerkin/test_electrochemistry_corners.py` pairs every kind of tag at a corner in both modes, and the balances now hold to 1e-12.

## 한국어

- `galerkin.electrochemistry`: **공유 모서리 절점의 경계 전류와 화학종 유량.**
  - **잘못된 점.** 구속된 태그 둘이 만나는 절점에서 각 행의 잔차를 그 태그 모두에 나눴습니다. 그래서 전류가 농도 태그의 몫을 잃었습니다. 지지 전해질 모드에서 지정 농도 태그가 전위 태그와 만나면, 보고된 사례에서 12.5 %가 어긋났습니다. 화학종 유량이 그 화학종을 지정하지 않는 태그에 매겨질 수도 있었습니다.
  - **바뀐 점.** 이제 각 행은 그 행을 지정하는 태그끼리만 나눕니다. 전위 행은 전위 태그에, 각 화학종 행은 bulk 태그와 그 화학종을 지정하는 농도 태그에 갑니다. Nernst–Planck에서 소거한 화학종은 bulk 태그와 지정 전위 태그에 나눕니다.
  - **0인 항목.** 전위를 지정하지 않는 bulk·농도 태그는 전류 0을, 태그는 지정하지 않는 화학종의 유량 0을 보고합니다.
  - **시험.** `tests/galerkin/test_electrochemistry_corners.py`가 두 모드에서 모든 종류의 태그를 모서리에서 짝지으며, 이제 수지가 1e-12까지 맞습니다.
