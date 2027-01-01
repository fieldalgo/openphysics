# Added

## English

- galerkin: **`solve_matched_contact_3d` can tell a normals callable which face each point is on.** A callable with a true `takes_faces` attribute is also given `faces=`, each point's slave face as an index into the slave tag's faces, so that a contact over several surfaces gives each point its own surface's normal without finding the point again. See [contact on matched faces](docs/packages/galerkin/matched_contact3d.md).

## 한국어

- galerkin: **`solve_matched_contact_3d`가 법선 callable에 점마다 어느 면 위에 있는지 알려 줄 수 있습니다.** `takes_faces` 속성이 참인 callable은 `faces=`, 곧 slave 태그의 면 번호로 된 점마다의 slave 면도 받으므로, 여러 곡면에 걸친 접촉이 점을 다시 찾지 않고 점마다 제 곡면의 법선을 줍니다. [맞물린 면의 접촉](packages/galerkin/matched_contact3d.md)을 보십시오.
