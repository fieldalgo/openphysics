# Changed

## English

- CAD meshing: **a very thin wall is laid at half the size.** The two planar faces of a locked thin wall less than h/8 thick are now sampled at h/2, not h, so its tetrahedra are no longer about h/t times as wide as they are thick. On the public NIST CTC-03 at h 29.745 mm, the tetrahedra with a mean ratio under 0.05 fall from 7,374 to 781 (e2) and from 5,556 to 612 (ap203), with about as many tetrahedra in all, and its largest thermal-structural stress from 11.93 to 3.02 MPa (ap203; 3.01 on a mesh at h/3). Of 42 public parts at their registered sizes, 37 are byte-identical and none is newly refused; five change (tetrahedra / under 0.05): CTC-03 e2 122,906/7,374 → 120,428/781, CTC-03 ap203 and the two rc files 135,502/5,556 → 133,618/612, and STC-10 e2 173,281/90 → 173,208/91. It helps parts with thin plates like CTC-03. Walls at least h/8 thick, such as case K3, mesh as before; a wall of exactly h/8 (0.1 mm at 0.8 mm) counts as at least h/8 however the part is moved or turned. A narrow planar band on such a wall keeps the finer step it gets beside a fillet.

## 한국어

- CAD 메시: **아주 얇은 벽은 크기의 절반으로 놓습니다.** 잠긴 얇은 벽 가운데 h/8보다 얇은 것의 두 평면 면을 이제 h가 아니라 h/2로 표본하므로, 그 사면체가 더는 두께보다 h/t배쯤 넓지 않습니다. 공개 NIST CTC-03(h 29.745 mm)에서 평균비 0.05 아래 사면체는 7,374개에서 781개(e2), 5,556개에서 612개(ap203)로 줄고 전체 사면체 수는 거의 같으며, 열-구조 최대 응력은 11.93에서 3.02 MPa로 내려갑니다(ap203; h/3 메시에서 3.01). 등록 크기의 공개 부품 42개 가운데 37개는 바이트까지 같고 새로 거부되는 것은 없습니다. 바뀌는 다섯(사면체 / 0.05 아래): CTC-03 e2 122,906/7,374 → 120,428/781, CTC-03 ap203과 rc 두 파일 135,502/5,556 → 133,618/612, STC-10 e2 173,281/90 → 173,208/91. CTC-03처럼 얇은 판이 있는 부품에 듣습니다. 사례 K3처럼 h/8 이상 두꺼운 벽은 전처럼 메시되고, 정확히 h/8인 벽(0.8 mm에서 0.1 mm)은 부품을 옮기거나 돌려도 h/8 이상으로 봅니다. 그런 벽 위의 좁은 평면 띠는 모깎기 옆에서 받는 더 고운 간격을 그대로 갖습니다.
