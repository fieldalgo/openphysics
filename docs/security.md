# Security

**English** | [한국어](locales/ko/pages/security.md)

Please report suspected vulnerabilities through GitHub's
[private vulnerability reporting](https://github.com/fieldalgo/openphysics/security/advisories/new).
Do not put exploit details, credentials or confidential models in a public issue.
Include the affected commit or package version, platform, reproduction steps,
expected impact and a minimal example without sensitive data.

OpenPhysics is under active development. Security fixes are developed on
`main`; there is no promised support period for historical package versions.
Numerical validation is documented in the [documentation index](README.md)
and the tested platforms in the [development guide](development.md).

## Browser Studio

`simcase-studio` is a local tool. It binds to loopback (`127.0.0.1`) by default,
has no accounts and no encryption, and is not a multi-user service: do not
expose it to an untrusted network. A non-loopback `--host` prints a warning.

Other web pages open in the same browser can still try to reach the local
server. The server refuses them before any route runs:

- **Host check (DNS rebinding).** A request is served only when its `Host`
  header names `127.0.0.1`, `localhost`, `::1`, the explicit `--host`, or the
  literal address the connection arrived on, with the port the server listens
  on. Anything else gets 403 (a malformed `Host` gets 400). Open Studio at `http://127.0.0.1:<port>` or
  `http://localhost:<port>`.
- **Origin check (cross-site requests).** A POST (or any method other than
  GET, HEAD, OPTIONS) whose `Origin` is not the Studio page's own origin gets
  403. Without `Origin`, a `Referer` from another origin or
  `Sec-Fetch-Site: cross-site`/`same-site` also gets 403. Requests that carry
  none of these headers, such as `curl` or a Python client, are served as before.
  So is an old browser that sends neither `Origin` nor `Sec-Fetch-Site` and
  suppresses `Referer`; current browsers send `Origin` on every POST.
- **Request bodies.** The optical routes (`/api/validate`, `/api/mesh`,
  `/api/run`, `/api/materials/preview`) accept only `Content-Type:
  application/json` (else 415, without echoing the body) of at most 1 MiB
  (else 413). The thermal routes keep their own limits.
- **Geometry size.** Evaluating a version 1 component costs about the square
  of its feature count, and more when features overlap. Studio therefore takes
  at most 64 features in a 2D or axisymmetric component on every route that
  reads its body as a `{"doc": ...}` envelope. The count is the raw length of
  `features`, before any parameter is evaluated or any feature dropped. A larger
  component is refused before any geometry is evaluated, with *component 'xs':
  65 features; Studio takes at most 64 per component.* at
  `geometry.components.xs.features`: the document, mesh, run, multiphysics,
  geometry lab and 3D model routes answer 400 with an `E-DOMAIN` diagnostic.
  - The heat, transient heat and Joule routes keep their own region limit of 64
    shapes (`geometry_limit_exceeded`, 413), which they check first.
  - The number comes from a rule fixed before measuring: 256, unless a
    synchronous check of a component at that size took over 60 s; then 128,
    then 64. Measured on 2026-12-03 (Intel Xeon 2.10 GHz, 4 vCPU, one process
    per request): overlapping circles on `/api/multiphysics/validate` took 524 s
    at 256 and 123 s at 128; at 64 the slowest check was 28 s (overlapping
    circles; crossing bars 2.7 s, disjoint squares 0.3 s), and the mesh preview of
    64 overlapping circles 46 s.
  - Below the limit a component of many overlapping curved features can still
    take tens of seconds to check.
  - A flat geometry block (no `version`) takes at most 256 shapes, counted the
    same way: *257 shapes in a flat geometry block; Studio takes at most 256.* at
    `geometry.shapes`, 400 with `E-DOMAIN`. Resolving a flat block subtracts
    every later shape from each, so its cost grows with the square of the count;
    by a rule fixed before measuring (the largest power of two from 64 at which
    the document and mesh routes each answered in 10 s or less), small disjoint
    squares meshed in 3.2 s at 256, 12.2 s at 512, 35 s at 1024, 148 s at 2048
    and over 600 s at 4096.
  - This is Studio's limit: Python and the command line take more.
- **Optical jobs.** At most 4 optical jobs run at once (more get 429); the
  server keeps the newest 16 finished optical jobs and frees older ones (an
  older job then answers 404, also to the workspace's Resume button). A
  failed job reports its error message; the traceback goes to the server log only.
- **Error replies.** A refusal written for users (a document, geometry,
  mesh-limit or mode-search refusal, meshine's `MeshingError` or
  `MeshInputError`, and the thermal routes' coded refusals) keeps its message. Any other failure of an optical or thermal request, job or
  view keeps its status and code and replies with the fixed message "Studio
  failed unexpectedly; the details are in the server log": its exception type,
  text and traceback go to the server log only (logger `simcase.studio`).
  An exception that no route handles, on any route, gets a 500 with the same
  message, the code `unexpected`, `Cache-Control: no-store` and the headers
  below. Its log record is one line with the method, the route's path pattern
  and the exception's type (not its text), followed by the innermost 20 frames
  of its traceback.
- **Files.** The workspace reads session, project and 3D model files in the
  browser. Where a reader copies a file's keys into a new object, that object has
  no prototype, so a key named `__proto__` stays an ordinary key: it is checked
  like any other key and written back when the file is saved again, and a file
  cannot set the prototype of an object the reader builds from it.
- **Pages.** Every response from the server's routes and refusals carries a
  Content-Security-Policy: scripts only from
  the server itself plus the one hashed inline script of the classic editor,
  no plugins, no framing (`frame-ancestors 'none'`, `X-Frame-Options: DENY`),
  network requests only to the same origin. Inline styles stay allowed
  (`style-src 'unsafe-inline'`). The classic editor writes document text
  (names, materials, parameters) as text, so a crafted model file cannot inject
  markup. The interactive API pages `/docs` and `/redoc`, which load Swagger UI
  from a CDN, are switched off, and so is the OpenAPI schema `/openapi.json`. The one third-party script, three.js, comes
  from the server itself too: unmodified files with recorded SHA-256 values
  ([browser-served files](third-party.md#browser-served-files)).

These checks do not depend on the FastAPI version or on the browser's Local
Network Access rules. They do not make Studio safe on a shared or untrusted
network: anyone who can reach the port can run jobs.
