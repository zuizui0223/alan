"""Render the Japanese evidence map from its reviewed JSON to PDF and PNG."""
import argparse
import io
import json
import os
import re
import subprocess
from functools import lru_cache
from pathlib import Path

import fitz
from fontTools import subset
from fontTools.ttLib import TTFont

ROOT = Path(__file__).resolve().parent
OUT = Path("output")
FONT_ROOT = Path(os.environ.get("NOTO_CJK_DIR", "/usr/share/fonts/opentype/noto"))
FACES = {
    "regular": "NotoSansCJK-Regular.ttc",
    "bold": "NotoSansCJK-Bold.ttc",
    "serif": "NotoSerifCJK-Bold.ttc",
}
GRADE = {
    "支持": ("07616c", "d4ede9", "circle"),
    "示唆": ("705016", "f7ebc8", "diamond"),
    "不一致": ("893f49", "f6e4e5", "triangle"),
    "空白": ("4c5b65", "e8eef0", "open"),
    "対象外": ("646c70", "edf0f0", "dash"),
}
WIDTH, HEIGHT, MARGIN = 1132, 688, 31
TABLE_RIGHT = WIDTH - MARGIN
ROUTE_W = 151
CELL_W = (TABLE_RIGHT-MARGIN-ROUTE_W)/4
INK, BODY, MUTED, TEAL = "172d37", "304954", "54666c", "245a68"


def rgb(value):
    return tuple(int(value[i:i+2], 16) / 255 for i in (0, 2, 4))


@lru_cache
def registered_face(key, characters):
    face = TTFont(FONT_ROOT / FACES[key], fontNumber=0)
    options = subset.Options()
    options.retain_gids = True
    subsetter = subset.Subsetter(options=options)
    subsetter.populate(text=characters)
    subsetter.subset(face)
    stream = io.BytesIO()
    face.save(stream)
    buf = stream.getvalue()
    return fitz.Font(fontbuffer=buf), buf


class Canvas:
    def __init__(self, data):
        self.doc = fitz.open()
        self.page = self.doc.new_page(width=WIDTH, height=HEIGHT)
        additions = "経路・実験環境支持示唆不一致空白対象外　"
        characters = "".join(sorted(set(json.dumps(data, ensure_ascii=False) + additions)))
        self.fonts = {}
        for key in FACES:
            font, buf = registered_face(key, characters)
            self.page.insert_font(fontname=key, fontbuffer=buf)
            self.fonts[key] = font

    def fill(self, x0, y0, x1, y1, colour):
        self.page.draw_rect(fitz.Rect(x0, y0, x1, y1), width=0, fill=rgb(colour), color=None)

    def rule(self, x0, y0, x1, y1, colour, width=.6):
        self.page.draw_line((x0,y0),(x1,y1), color=rgb(colour), width=width)

    def width(self, value, font, size):
        return self.fonts[font].text_length(value, fontsize=size)

    def write(self, x, y, value, size, font="regular", colour=INK, maxwidth=None):
        if maxwidth:
            width = self.width(value,font,size)
            if width > maxwidth:
                size = size * maxwidth / width
        self.page.insert_text((x,y), value, fontname=font, fontsize=size, color=rgb(colour))

    def wrap(self, value, width, size, font):
        # Preserve figure-source line breaks. Only wrap if the text cannot
        # fit even using the modest reduction allowed for a single source line.
        result = []
        for line in str(value).splitlines():
            if self.width(line,font,size) <= width/0.91:
                result.append(line)
                continue
            current = ""
            for char in line:
                candidate = current + char
                if current and self.width(candidate,font,size)>width:
                    result.append(current)
                    current=char
                else:
                    current=candidate
            if current:
                result.append(current)
        return result

    def paragraph(self, x, y, value, width, size, font="regular", colour=BODY, step=None):
        for line in self.wrap(value,width,size,font):
            self.write(x,y,line,size,font,colour,width)
            y += step or size*1.45
        return y

    def badge(self, x, y, grade):
        fg,bg,mark=GRADE[grade]
        size=10.4
        self.fill(x,y,x+15+self.width(grade,"bold",size)+4,y+16,bg)
        cx,cy=x+6.6,y+8
        if mark in ("circle","open"):
            self.page.draw_circle((cx,cy),2.4,color=rgb(fg),width=.85,
                                  fill=rgb(fg) if mark=="circle" else None)
        elif mark=="dash":
            self.rule(cx-2.5,cy,cx+2.5,cy,fg,1)
        else:
            points=([(cx,cy-2.8),(cx+2.8,cy),(cx,cy+2.8),(cx-2.8,cy)]
                    if mark=="diamond" else [(cx,cy-3),(cx+3,cy+2.6),(cx-3,cy+2.6)])
            self.page.draw_polyline(points+[points[0]],width=.35,color=rgb(fg),fill=rgb(fg))
        self.write(x+13,y+11.8,grade,size,"bold",fg)


def draw(canvas, data):
    # All y values refer to page-space positions, with the origin at top left.
    c=canvas
    c.write(MARGIN,52,data["title"],27.5,"serif",INK,WIDTH-2*MARGIN)
    c.write(MARGIN,79,data["subtitle"],13.25,"regular",MUTED,WIDTH-2*MARGIN)
    top,head_bottom=96,132
    c.fill(MARGIN,top,TABLE_RIGHT,head_bottom,"eaf2f3")
    c.rule(MARGIN,top,TABLE_RIGHT,top,"28515d",1.9)
    c.write(MARGIN+10,top+22,"経路・実験環境",11,"bold","44606b")
    body_x=MARGIN+ROUTE_W
    for i,label in enumerate(data["columns"]):
        x=body_x+i*CELL_W
        c.write(x+10,top+22,label,13,"bold","254754",CELL_W-19)
    c.rule(MARGIN,head_bottom,TABLE_RIGHT,head_bottom,"a7bfc4",.8)
    y=head_bottom
    for row in data["rows"]:
        q=84
        for cell in row["cells"]:
            title=cell["title"]
            more=sum(len(c.wrap(item,CELL_W-20,12,"regular")) for item in cell["lines"])
            ntitle=len(c.wrap(title,CELL_W-20,13.1,"bold"))
            q=max(q,35+ntitle*17+more*17)
        c.fill(MARGIN,y,body_x,y+q,"f2f6f6")
        c.write(MARGIN+10,y+18,row["id"],12,"bold",TEAL)
        next_y=c.paragraph(MARGIN+10,y+40,row["name"],ROUTE_W-18,14.0,"bold",INK,18)
        c.paragraph(MARGIN+10,next_y+3,row["habitat"],ROUTE_W-19,10.15,"regular",MUTED,13.6)
        for j,cell in enumerate(row["cells"]):
            x=body_x+j*CELL_W
            grade=cell["grade"]
            if grade in {"NA","N/A","対象外(NA)"}:
                grade="対象外"
            tints={"支持":"eef8f6","示唆":"fcf8ec","不一致":"fcf1f1","空白":"f2f5f6","対象外":"fafbfb"}
            c.fill(x,y,x+CELL_W,y+q,tints[grade])
            if grade != "対象外":
                c.badge(x+10,y+8,grade)
            next_y=y+41
            if cell["title"]:
                next_y=c.paragraph(x+10,next_y,cell["title"],CELL_W-19,13.1,"bold",INK,17)
            for item in cell["lines"]:
                next_y=c.paragraph(x+10,next_y+1,item,CELL_W-19,12,"regular",BODY,16)
        c.rule(MARGIN,y+q,TABLE_RIGHT,y+q,"acbec1" if row != data["rows"][-1] else "446975",
               .65 if row != data["rows"][-1] else 1.3)
        y+=q
    for i in range(4):
        x=body_x+i*CELL_W
        c.rule(x,top+.8,x,y,"c9d8db",.55)

    y+=16
    note_w=(TABLE_RIGHT-MARGIN-19)/2
    ends=[]
    for i,slot in enumerate(("bridge","cross")):
        note=data[slot]
        x=MARGIN + i*(note_w+19)
        next_y=c.paragraph(x+10,y+12,note["title"],note_w-13,13.7,"bold",TEAL,18)
        for item in note["lines"]:
            next_y=c.paragraph(x+10,next_y,item,note_w-14,11.3,"regular",BODY,16)
        c.rule(x+1,y+1,x+1,next_y-11, "438091",2.0)
        ends.append(next_y)
    y=max(ends)+.5
    c.rule(MARGIN,y,TABLE_RIGHT,y,"c0ced1",.65)
    y+=15
    for item in data["footer"]:
        y=c.paragraph(MARGIN,y,item,TABLE_RIGHT-MARGIN,10.5,"regular",MUTED,15.7)
    return y+5


def produce(source, output):
    data=json.loads(source.read_text(encoding="utf-8"))
    if len(data["columns"])!=4 or len(data["rows"])!=4 or any(len(r["cells"])!=4 for r in data["rows"]):
        raise ValueError("Expected four rows with four cells each")
    canvas=Canvas(data)
    last_y=draw(canvas,data)
    if last_y>HEIGHT:
        raise ValueError(f"Figure exceeds the page height by {last_y-HEIGHT:.2f} pt")
    canvas.page.set_cropbox(fitz.Rect(0,0,WIDTH,last_y))
    canvas.doc.set_metadata({"title":data["title"],"subject":data["subtitle"],"author":"ALAN"})
    output.mkdir(parents=True,exist_ok=True)
    prefix=output/"ALAN_Fig3_evidence_map"
    pdf=prefix.with_suffix(".pdf")
    canvas.doc.save(pdf,garbage=4,deflate=True)
    canvas.doc.close()
    with fitz.open(pdf) as doc:
        if len(doc)!=1:
            raise ValueError("More than one PDF page")
        actual=re.sub(r"\s+","",doc[0].get_text())
        for row in data["rows"]:
            if re.sub(r"\s+","",row["name"]) not in actual:
                raise ValueError(f'PDF text check failed for {row["name"]}')
    subprocess.run(["pdftoppm","-cropbox","-singlefile","-r","168","-png",str(pdf),str(prefix)],check=True)
    return pdf


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("source",type=Path,nargs="?",default=ROOT/"map_content.json")
    parser.add_argument("--output",type=Path,default=OUT)
    args=parser.parse_args()
    print(produce(args.source,args.output))
