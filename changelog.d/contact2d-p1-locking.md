# Fixed

## English

- `simcase`: **`mechanics.contact2d` says when its bodies are too stiff.** A cantilever pressed at its end by a cylinder with one element through its thickness gave 2.4 times the true contact force without a word, and a thin nearly incompressible block up to 7 times. The run now reports `W-P1-LOCKING` at `mesh.element_size`, from the stress of each body. No result changes. [What it judges](docs/packages/simcase/mechanics_contact2d.md#sliding-and-friction).

## 한국어

- `simcase`: **`mechanics.contact2d`가 물체가 지나치게 뻣뻣할 때 알립니다.** 두께에 요소가 하나인 외팔보의 끝을 원통으로 누르면 접촉력이 참값의 2.4배, 거의 비압축성인 얇은 블록은 7배까지 나오는데도 아무 말이 없었습니다. 이제 물체마다 자기 응력으로 판단해 `mesh.element_size` 경로에서 `W-P1-LOCKING`을 냅니다. 결과는 바뀌지 않습니다. [무엇을 판단하는가](packages/simcase/mechanics_contact2d.md#미끄러짐과-마찰).
