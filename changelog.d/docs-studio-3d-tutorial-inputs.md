# Changed

## English

- `simcase`: **the Studio 3D tutorial's check now also fails when the page tells the reader a value its steps do not perform.** The script typed its own temperature, `t_ox`, element size and `cx`, and picked its own faces, so an instruction that contradicted the page could pass. It now asserts each of these against the page's instruction sentence (English and Korean), and the face numbers against the server's face ids. Two labels the page named are not on screen at their step: step 4's disclosure is *Why steps show*, not **Details**, and step 7's cut and probe need the run computed again, not a **Recompute** button. [Tutorial](docs/packages/simcase/studio_3d_tutorial.md).

## 한국어

- `simcase`: **Studio 3D 따라하기의 점검이 이제 페이지가 단계에서 하지 않는 값을 독자에게 알려 줄 때도 실패합니다.** 스크립트는 온도, `t_ox`, 요소 크기, `cx`를 스스로 넣고 면도 스스로 골랐으므로, 페이지와 어긋난 지시가 통과할 수 있었습니다. 이제 이 값들을 페이지의 지시 문장(영어와 한국어)에 견주고, 면 번호는 서버의 면 id에 견줍니다. 페이지가 이름을 댄 두 라벨은 그 단계 화면에 없습니다: 4단계의 펼침은 **Details**가 아니라 *Why steps show*이고, 7단계의 단면과 탐침은 **Recompute** 단추가 아니라 실행을 다시 계산해야 합니다. [따라하기](packages/simcase/studio_3d_tutorial.md).
