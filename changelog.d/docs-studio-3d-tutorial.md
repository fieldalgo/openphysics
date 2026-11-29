# Added

## English

- `simcase`: **a Studio 3D tutorial walks through both experimental 3D cards.** [Tutorial: your first 3D heat model in Studio](docs/packages/simcase/studio_3d_tutorial.md) goes from the layer-stack card's picked face to a fixed temperature, a run, a second run with a thinner oxide and the comparison, a cut through the oxide's middle and its CSV, a mesh refused as too fine, the copper via card's cylinder moved across a side, and a saved project, and ends with the limits a reader meets (one 3D model per project, the default mesh's Tmax rise about 8 % low, cut files in metres). Every quoted text is what Studio shows: `tools/studio_browser/model3d_tutorial_browser.mjs` performs the steps in a browser, asserts each quote of the English page, checks that the Korean page quotes the same texts, and compares the mesh-dependent numbers (stated for meshloom 0.0.2 on Linux) with the run records. No Studio text or behaviour changes.

## 한국어

- `simcase`: **Studio 3D 튜토리얼이 실험적 3D 카드 두 장을 따라갑니다.** [튜토리얼: Studio에서 처음 만드는 3D 열 모델](packages/simcase/studio_3d_tutorial.md)은 층 스택 카드에서 고른 면에 온도를 고정하고 실행한 뒤, 얇은 산화막으로 다시 실행해 비교하고, 산화막 가운데를 잘라 CSV로 내보내고, 너무 촘촘해 거부된 메시를 만나고, 구리 비아 카드의 원통을 옆면 너머로 옮기고, 프로젝트를 저장합니다. 끝에서 만나게 되는 한계(프로젝트당 3D 모델 하나, 기본 메시의 Tmax 상승이 8 %쯤 낮음, 단면 파일은 미터 단위)를 적습니다. 인용한 글은 모두 Studio가 보이는 그대로입니다. `tools/studio_browser/model3d_tutorial_browser.mjs`가 브라우저에서 단계를 수행해 영어 페이지의 인용을 하나하나 확인하고, 한국어 페이지가 같은 글을 인용하는지 확인하며, 메시에 따라 달라지는 수(Linux의 meshloom 0.0.2 기준)를 실행 기록과 비교합니다. Studio의 글이나 동작은 바뀌지 않습니다.
