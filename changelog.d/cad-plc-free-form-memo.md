# Changed

## English

- Studio CAD worker: **the replay for meshing asks the kernel once per point and face on free-form faces.** Sampling a spline or revolution face asks the kernel for the closest point and the outward normal at each sample point. Each such query copies the whole body for its rollback: 13.6 ms a call on a 663-face part. Three in four calls on the NIST CTC-02 parts asked again for a point and face already asked. The worker now keeps each answer for the rest of the sampling, so the reply is the same. On nist_ctc_02_asme1_rc the `--plc` replay at h 58.4 mm drops from 274 s to 170 s; it still runs past its limit and ends with the same refusal. [CAD document version 6](docs/packages/simcase/cad_document_v6.md).

## 한국어

- Studio CAD 작업기: **메시용 재생이 자유곡면에서 점과 면마다 커널에 한 번만 묻습니다.** 스플라인이나 회전면을 표본 추출할 때는 표본점마다 커널에 가장 가까운 점과 바깥 법선을 묻습니다. 그런 질의는 되돌리기를 위해 몸체 전체를 복사하므로, 663면 부품에서 한 번에 13.6 ms가 걸립니다. NIST CTC-02 부품에서는 네 번 중 세 번이 이미 물은 점과 면을 다시 물었습니다. 이제 작업기는 각 답을 그 표본 추출이 끝날 때까지 간직하므로 응답은 그대로입니다. nist_ctc_02_asme1_rc의 `--plc` 재생(h 58.4 mm)은 274초에서 170초로 줄었습니다. 여전히 한도를 넘기고 같은 거부로 끝납니다. [CAD 문서 버전 6](packages/simcase/cad_document_v6.md).
