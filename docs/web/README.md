# Crystal structures in a web browser

A page that reads a crystal structure file (CIF or POSCAR), or one of the minerals of the package, draws it, and shows its paper, density, planes, distances and sites. The calculation is CrystalStructures.jl compiled to WebAssembly by [StaticRuntime.jl](https://github.com/brenhinkeller/StaticRuntime.jl). Nothing is sent anywhere.

```sh
julia --project=docs/web -e 'using Pkg; Pkg.instantiate()'      # Julia 1.14 or later
julia --project=docs/web docs/web/build.jl                      # writes docs/web/build and docs/web/data
node docs/web/check.mjs                                         # Node.js 24 or later: every mineral, and damaged files
cd docs/web && python3 -m http.server                           # then open http://localhost:8000
```

The browser needs 64-bit WebAssembly: Firefox 134 or Chrome 133, or later. `?mineral=quartz` after the address opens that one first.

- `build.jl`: what the page asks for (`describe`, `draw`, `plane`, `convert_file`) and what it is sent, in Julia, and the compilation
- `page.js`, `index.html`: the page. The drawing is WebGL, without other libraries
- `check.mjs`: calls the compiled library without a browser
