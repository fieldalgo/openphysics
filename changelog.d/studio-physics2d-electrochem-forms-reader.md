# Changed

## English

- Studio: on the 2D physics page, the electrochemistry forms take what the kind's reader takes, and offer only its units. Each field names the quantity the reader reads at its path, and its label lists that quantity's menu from `GET /api/quantities`. The page refuses only a value that is not a number and a unit; the reader's refusal shows at the row. Before, the forms refused a transfer coefficient of 1.5, a porosity of 1, a bulk without a potential, degC and A/m² with a superscript, and offered mA/cm^2 for an inward current, which the reader refuses. The 2D page loads an adapter's menus once, with its examples (`menusUrl`).

## 한국어

- Studio: 2D 물리 화면에서 전기화학 양식은 종류의 읽는 쪽이 받는 것을 받고, 그 단위만 내놓습니다. 칸마다 그 경로에서 읽는 쪽이 읽는 양을 가리키고, 이름표는 `GET /api/quantities`에서 가져온 그 양의 메뉴를 보입니다. 화면은 수와 단위가 아닌 값만 거부하고, 읽는 쪽의 거부는 그 행에 보입니다. 전에는 양식이 전달 계수 1.5, 공극률 1, 전위 없는 벌크, degC, 위 첨자로 쓴 A/m²를 거부했고, 읽는 쪽이 거부하는 mA/cm^2를 들어오는 전류에 내놓았습니다. 2D 화면은 어댑터의 메뉴를 예제와 함께 한 번 읽습니다(`menusUrl`).
