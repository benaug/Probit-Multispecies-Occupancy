-- Run from the repository root with pandoc lua docs/build.lua.
local output = 'docs/_site/'
pandoc.system.make_directory(output, true)

local function render(source, page, title)
  pandoc.pipe('pandoc', {
    source, '--from=markdown+tex_math_dollars', '--standalone', '--mathml',
    '--metadata=lang:en', '--metadata=pagetitle:' .. title,
    '--include-in-header=docs/style.html', '--lua-filter=docs/pages.lua',
    '--fail-if-warnings', '--output=' .. output .. page
  }, '')
  print(source .. ' -> ' .. output .. page)
end

render('README.md', 'index.html', 'Multispecies probit occupancy models in NIMBLE')
render('Model-and-sampler.md', 'Model-and-sampler.html', 'Model and sampler details')
