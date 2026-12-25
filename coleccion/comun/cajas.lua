-- Convierte divs y spans semánticos en LaTeX:
--   ::: {.error-frecuente titulo="..."}   ::: {.idea-clave}   ::: {.nota-diseno}
--   [matriz de rigidez]{.indice}          entrada en el índice alfabético
--   [texto]{.indice entrada="rigidez!matriz de"}   con subentrada (! separa niveles)
local cajas = { ["error-frecuente"]="errorfrecuente", ["idea-clave"]="ideaclave",
                ["nota-diseno"]="notadiseno" }
local sin_tilde = { ["á"]="a",["é"]="e",["í"]="i",["ó"]="o",["ú"]="u",["ü"]="u",["ñ"]="nz",
  ["Á"]="a",["É"]="e",["Í"]="i",["Ó"]="o",["Ú"]="u",["Ñ"]="nz" }

function Div(el)
  for clase, env in pairs(cajas) do
    if el.classes:includes(clase) then
      local t = el.attributes["titulo"]
      local ini = "\\begin{"..env.."}"
      if t then
        local tex = pandoc.write(pandoc.Pandoc(pandoc.read(t, "markdown").blocks), "latex")
        ini = ini .. "[{" .. tex:gsub("%s+$", "") .. "}]"
      end
      local b = pandoc.List({ pandoc.RawBlock("latex", ini) })
      b:extend(el.content)
      b:insert(pandoc.RawBlock("latex", "\\end{"..env.."}"))
      return b
    end
  end
end

local function clave(s)
  return (s:gsub("[%z\1-\127\194-\244][\128-\191]*", sin_tilde)):lower()
end

function Span(el)
  if el.classes:includes("indice") then
    local niveles = {}
    for n in (el.attributes["entrada"] or pandoc.utils.stringify(el)):gmatch("[^!]+") do
      niveles[#niveles+1] = clave(n) .. "@" .. n
    end
    local r = pandoc.List(el.content)
    r:insert(pandoc.RawInline("latex", "\\index{" .. table.concat(niveles, "!") .. "}"))
    return r
  end
end
