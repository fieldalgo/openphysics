# Fixed

## English

- `simcase` Studio: **a page keeps the values of a document as they are written.** Every kind of document was opened with its values in other units, each form was applied unchanged and each number was changed once.
  - Applying a form in which nothing was changed is no edit, on every page. Before, *Set times* of a 3D heat study and *Set range* of a moisture study replaced uneven times (0, 2, 10 min) by equal steps, and forms with a unit the page did not know refused.
  - A field takes every unit the document reader takes for its value. Many refused the unit their own value was written in: temperatures in degC, frequencies in GHz, conductivities in W/(cm K), potentials in mV, element sizes in cm or um, and others in the 3D models, 2D magnetics, 2D flow and plates and shells. 2D magnetics offered mV/m for an electric field, which the reader refuses.
  - 2D flow shows velocities, tractions and body forces written as `{"unit", "values"}`. A velocity or traction written so stood empty, and with such a body force the page was not drawn.
  - [Values as they are written](docs/packages/simcase/studio_3d.md).

## 한국어

- `simcase` Studio: **화면이 문서의 값을 적힌 대로 지킵니다.** 모든 종류의 문서를 다른 단위로 써서 열고, 칸마다 고치지 않고 적용해 보고, 숫자를 하나씩 바꿔 보았습니다.
  - 아무것도 고치지 않은 칸을 적용하는 것은 어느 화면에서나 편집이 아닙니다. 전에는 3D 열의 *Set times*와 수분의 *Set range*가 고르지 않은 시각(0, 2, 10 min)을 고른 간격으로 바꾸었고, 화면이 모르는 단위가 든 칸은 거부했습니다.
  - 칸은 문서를 읽는 쪽이 그 값에 받는 모든 단위를 받습니다. 제 값이 적힌 단위를 거부하던 칸이 많았습니다. 3D 모델, 2D 자기, 2D 유동, 판과 셸에서 degC로 적은 온도, GHz 주파수, W/(cm K) 열전도도, mV 전위, cm나 um로 적은 요소 크기 등입니다. 2D 자기는 읽는 쪽이 거부하는 mV/m를 전기장의 단위로 내놓았습니다.
  - 2D 유동이 `{"unit", "values"}`로 적은 속도, 견인력, 체적력을 보여 줍니다. 그렇게 적은 속도와 견인력은 빈칸이었고, 체적력이 있으면 화면이 그려지지 않았습니다.
  - [적힌 대로 두는 값](packages/simcase/studio_3d.md).
