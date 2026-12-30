-- Local previews open the working files. Pages links to the corresponding Git revision.
local onPages = os.getenv('GITHUB_ACTIONS') == 'true'
local repo = 'https://github.com/' .. (os.getenv('GITHUB_REPOSITORY') or 'benaug/Probit-Multispecies-Occupancy')
local revision = os.getenv('GITHUB_SHA') or 'main'

function Link(link)
  local path = link.target
  if link.title == 'Formatted documentation' then
    link.target = repo
    link.content = pandoc.Inlines('View repository on GitHub')
    link.title = ''
  elseif path:match('^Model%-and%-sampler%.md') then
    link.target = path:gsub('^Model%-and%-sampler%.md', 'Model-and-sampler.html')
  elseif path:match('^README%.md') then
    link.target = path:gsub('^README%.md', 'index.html')
  elseif not path:match('^[%a][%w+.-]*:') and not path:match('^[#/]') then
    if onPages then
      local kind = path:match('/$') and 'tree' or 'blob'
      link.target = repo .. '/' .. kind .. '/' .. revision .. '/' .. path
    else
      link.target = '../../' .. path
    end
  end
  return link
end

-- Pandoc's MathML writer needs explicit equation numbers in place of LaTeX tags.
function Math(equation)
  equation.text = equation.text:gsub('\\tag{(%d+)}', '\\qquad (%1)')
  return equation
end

-- GitHub displays the SVG in the README. Pages uses it as a print and no-script fallback.
local function readFigure(path)
  local file = assert(io.open(path, 'r'))
  local content = file:read('*a')
  file:close()
  return content
end

function Figure(fig)
  local image = fig.content[1].content[1]
  if image.t == 'Image' and image.src == 'docs/species-correlations.svg' then
    local interactive = readFigure('docs/species-correlations.html')
    local fallback = '<div class="pp-static">' .. readFigure(image.src) .. '</div>'
    return pandoc.RawBlock('html', interactive .. fallback)
  end
end

function Para(para)
  local link = para.content[1]
  if #para.content == 1 and link.t == 'Link' and link.title == 'Interactive occupancy figure' then
    return {}
  end
end
