-- h_shape.lua
-- Quarter-face H-shaped magnet for FEMM (magnetics)
-- Prompts for geometry, draws conductor/yoke polygon and outer rectangular region,
-- and applies Dirichlet boundary to the three outer rectangle sides requested.

local s     = 55.43  -- sagitta
local h     = 50   -- aperture height (full height)
local w     = 151.29  -- pole width
local w_leg = 75.26   -- yoke / leg width
local c_h   = 51    -- conductor height
local c_w   = 75    -- conductor width
local dx    = 4    -- insulation margin between conductor and yoke
local J     = 558.57   -- define series current (amps)
local Nturns = 24  -- set number of turns as needed

-- Nose dimensions (fraction of pole width/height)
local dent_pole_h = 0.3
local dent_pole_w = 0.2

-- Corner cut parameters (fractions of w_leg)
local dl_int = 0.25   -- interior corner cut factor
local dl_ext = 0.5   -- exterior corner cut factor
local dli = dl_int * w_leg
local dle = dl_ext * w_leg
local curve_margin = 0.15 * w/2  -- margin before pole edge to start curve (to avoid too tight curvature)


local half_h = h/2
local new_w2 = w/2 + dent_pole_w * w/2
local new_half_h = half_h + dent_pole_h * h/2
if dent_pole_h < 0 then
    new_half_h = half_h 
end


newdocument("magnetics")
mi_probdef(0, "millimeters")

-- Define the quarter-face H polygon points 
-- (0,h/2) (w/2,h/2) (w/2,h/2+c_h+dx) (w/2+c_w+dx,h/2+c_h+dx)
-- (w/2+c_w+dx,0) (w/2+c_w+dx+w_leg,0) (w/2+c_w+dx+w_leg,h/2+c_h+dx+w_leg)
-- (0,h/2+c_h+dx+w_leg) (0,h/2)
local pts = {
    {x = 0,                                     y =  half_h},
    {x = w/2,                                   y =  half_h},
    --{x = w/2,                                 y =  half_h+dent_pole_h * h/2},
    {x = new_w2,                                y =  new_half_h},
    {x = new_w2,                                y =  new_half_h+10},

    -- continue previous polygon
    {x = new_w2,                                 y =  half_h + c_h + dx},
    {x = new_w2 + c_w + dx,                      y =  half_h + c_h + dx},
    {x = new_w2 + c_w + dx,                      y =  0},
    {x = new_w2 + c_w + dx + w_leg,              y =  0},
    {x = new_w2 + c_w + dx + w_leg,              y =  half_h + c_h + dx + w_leg*(1-dl_ext)},
    {x = new_w2 + c_w + dx + w_leg*(1-dl_ext),   y =  half_h + c_h + dx + w_leg},
    {x = dli,                                    y =  half_h + c_h + dx + w_leg},
    {x = 0,                                      y =  half_h + c_h + dx + w_leg*(1-dl_int)},
    {x = 0,                                      y =  half_h}  -- closes polygon
}
local i = 1
while pts[i] do
    mi_addnode(pts[i].x, pts[i].y)
    i = i + 1
end

i = 1
while pts[i] and pts[i+1] do
    if pts[i].arc_to_next then
        mi_addarc(pts[i].x, pts[i].y, pts[i+1].x, pts[i+1].y, pts[i].arc_to_next)
    else
        mi_addsegment(pts[i].x, pts[i].y, pts[i+1].x, pts[i+1].y)
    end
    i = i + 1
end

-- Outer simulation rectangle, chamfered at the top-right and top-left
-- using dle and dli offsets so the top-right becomes two points:
-- (rect_right, rect_top - dle) and (rect_right - dle, rect_top)
-- and the top-left becomes: (dli, rect_top) and (0, rect_top - dli)
local rect_right = 2* (w/2 + c_w + dx + w_leg)   -- 2x the width of the geometry
local rect_top = 2* (half_h + c_h + dx + w_leg)  -- 2x the height of the geometry
local rect = {
    {x=0,              y=0},
    {x=rect_right,     y=0},
    {x=rect_right,     y=rect_top},
    {x=rect_right,y=rect_top},
    {x=0,            y=rect_top},
    {x=0,              y=rect_top },
    {x=0,              y=0}
}
local i = 1
while rect[i] do
    mi_addnode(rect[i].x, rect[i].y)
    i = i + 1
end

i = 1
while rect[i] and rect[i+1] do
    mi_addsegment(rect[i].x, rect[i].y, rect[i+1].x, rect[i+1].y)
    i = i + 1
end

-- Create a Dirichlet boundary property and apply it to the three segments:
mi_addboundprop("Dirichlet", 0, 0, 0, 0, 0)  

-- Helper to set boundary on a segment by selecting near its midpoint
-- Apply Dirichlet boundaries directly
local rect_edges = {
    {0,half_h,  0,0},     -- left
    {0,half_h+c_h+dx+w_leg, 0,half_h}, -- left extension
    {0,250, 0,half_h+c_h+dx+w_leg}, -- left extension top
    {0,250,  350,250}, -- top
    {350,250,350,0}    -- right
}

local i = 1
while rect_edges[i] do
    local x1,y1,x2,y2 = rect_edges[i][1], rect_edges[i][2], rect_edges[i][3], rect_edges[i][4]
    local mx = (x1 + x2)/2
    local my = (y1 + y2)/2
    mi_selectsegment(mx, my)
    mi_setsegmentprop("Dirichlet", 0, 0,0 ,0)
    mi_clearselected()
    i = i + 1
end
-- Zoom to fit all
mi_zoomnatural()

-- Add conductor polygon (quartet points clockwise) and label
local x_left = w/2 + dx/2
local x_right = w/2 + dx/2 + c_w
local y_bottom = half_h + dx/2
local y_top = half_h + c_h + dx/2

local cond_pts = {
    {x = new_w2 + dx/2,         y = half_h+dx/2},
    {x = new_w2 + dx/2,         y = half_h + c_h+dx/2},
    {x = new_w2 + dx/2 + c_w,   y = half_h + c_h+dx/2},
    {x = new_w2 + dx/2 + c_w,   y = half_h+dx/2}
}

-- add conductor nodes
local i = 1
while cond_pts[i] do
    mi_addnode(cond_pts[i].x, cond_pts[i].y)
    i = i + 1
end

-- add conductor segments
i = 1
while cond_pts[i] and cond_pts[i+1] do
    mi_addsegment(cond_pts[i].x, cond_pts[i].y, cond_pts[i+1].x, cond_pts[i+1].y)
    i = i + 1
end
-- close conductor polygon
local n = 1
while cond_pts[n] do n = n + 1 end
local last = n - 1
mi_addsegment(cond_pts[last].x, cond_pts[last].y, cond_pts[1].x, cond_pts[1].y)


-- create a circuit property named "SeriesCoil" carrying current J
mi_addcircprop("SeriesCoil", J, 1)  -- series circuit :contentReference[oaicite:2]{index=2}



-- import materials from FEMM library
mi_getmaterial("Copper")
mi_getmaterial("Air")
mi_getmaterial("Cold rolled low carbon strip steel")


-- Air regions: place block labels at (w/4,h/4) and (300,200) with mesh size = 3
mi_addblocklabel(w/4, half_h/2)   -- (w/4,h/4)
mi_selectlabel(w/4, half_h/2)
mi_setblockprop("Air", 0, 3, 0, 0, "", 0)
mi_clearselected()

mi_addblocklabel(300, 200)
mi_selectlabel(300, 200)
mi_setblockprop("Air", 0, 10, 0, 0, "", 0)
mi_clearselected()


-- Yoke
local yx = w/2 + c_w + dx + w_leg/2
local yy = half_h + (c_h + dx + w_leg)/2
mi_addblocklabel(yx, yy)
mi_selectlabel(yx, yy)
mi_setblockprop("Cold rolled low carbon strip steel", 0, 2, 0, 0, "", 0)
mi_clearselected()

-- Conductor
local cx = w/2 + dx/2 + c_w/2
local cy = half_h + c_h/2
mi_addblocklabel(cx, cy)
mi_selectlabel(cx, cy)
-- Copper (group=2)
mi_setblockprop("Copper", 0, 3, "SeriesCoil", 0, 2, Nturns)  -- :contentReference[oaicite:3]{index=3}
-- Steel (group=1), no circuit:
mi_setblockprop("Cold rolled low carbon strip steel", 0, 2, "<None>", 0, 1, 0)mi_clearselected()

--integration path for the field integrity
mi_addnode(w/2,0)
mi_addsegment(0,0,w/2,0)