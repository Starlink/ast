-- Pandoc filter that converts one release section of ast.news to the LaTeX
-- used in sun_master.tex.  RELEASING.md gives the command.  The metadata
-- value "version" chooses the release.

local List = require 'pandoc.List'

-- Return the blocks between the heading of a release and that of the next.
local function release(blocks, version)
  local out, found = List(), false
  for _, b in ipairs(blocks) do
    if b.t == 'Header' and b.level == 1 then
      if found then break end
      found = pandoc.utils.stringify(b) == 'Main Changes in V' .. version
    elseif found then
      out:insert(b)
    end
  end
  if not found then error('ast.news has no section for V' .. version) end
  return out
end

-- Make a heading a subsubsection, in title case.
local minor = { ['and'] = true, ['in'] = true, ['of'] = true, ['the'] = true }
local function title(h)
  local first = true
  h.content = h.content:map(function(x)
    if x.t == 'Str' then
      if first or not minor[x.text] then
        x.text = x.text:gsub('^%l', string.upper)
      end
      first = false
    end
    return x
  end)
  h.identifier = ''
  h.level = 3
  return h
end

-- Start a new line after each sentence, but not after an initial.  The name
-- of an AST function can begin a sentence.
local function sentences(inlines)
  for i = 2, #inlines - 1 do
    local a, b = inlines[i - 1], inlines[i + 1]
    if inlines[i].t == 'Space' or inlines[i].t == 'SoftBreak' then
      local before = pandoc.utils.stringify(a)
      local after = pandoc.utils.stringify(b)
      if before:match('%.[”)]?$') and not before:match('^%u%.$')
         and (after:match('^[“(]?%u') or after:match('^ast%u')) then
        inlines[i] = pandoc.SoftBreak()
      else
        inlines[i] = pandoc.Space()
      end
    end
  end
  return inlines
end

-- Write the suffix of a generic function, such as astMask<X>, in the way
-- that the rest of the document does.
local function generic(s)
  local a, x, b = s.text:match('^(.*)<(%w+)>(.*)$')
  if a then
    return { pandoc.Str(a), pandoc.RawInline('latex', '$<$' .. x .. '$>$'),
             pandoc.Str(b) }
  end
end

-- Lists within an item keep their bullets.  Paragraphs are used throughout
-- because pandoc marks a list without them with a macro that is not defined.
local function paragraphs(items)
  return List(items):map(function(item)
    return List(item):map(function(b)
      if b.t == 'Plain' then b = pandoc.Para(b.content) end
      if b.t == 'OrderedList' or (b.t == 'Para' and #b.content > 0 and
         pandoc.utils.stringify(b.content[1]):match('^%d+[.)]$')) then
        error('a line begins with a number and a full stop, which Markdown ' ..
              'takes to be a numbered list: ' ..
              pandoc.utils.stringify(b):sub(1, 60))
      end
      if b.t == 'BulletList' then b.content = paragraphs(b.content) end
      return b
    end)
  end)
end

function Pandoc(doc)
  local version = pandoc.utils.stringify(doc.meta.version or '')
  local blocks = release(doc.blocks, version):map(function(b)
    if b.t == 'Header' then return title(b) end
    if b.t == 'BulletList' then
      return pandoc.OrderedList(paragraphs(b.content),
        pandoc.ListAttributes(1, 'DefaultStyle', 'DefaultDelim'))
    end
    return b
  end)
  return pandoc.Pandoc(blocks):walk{ Inlines = sentences }:walk{ Str = generic }
end
