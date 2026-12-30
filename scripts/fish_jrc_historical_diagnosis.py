"""Historical JRC directory diagnosis; no credentials, no fish outcomes."""
import requests,json,re
from pathlib import Path
from html.parser import HTMLParser
class Links(HTMLParser):
    def __init__(self):super().__init__();self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag=='a':
            for k,v in attrs:
                if k=='href':self.links.append(v)
root='https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GSWE/'
paths=['','MonthlyHistory/','MonthlyHistory/VER5-0/','MonthlyHistory/VER5-0/tiles/','MonthlyHistory/VER5-0/tiles/2000/2000_07/','MonthlyHistory/VER1-0/','MonthlyHistory/VER1-0/tiles/','MonthlyHistory/VER1-0/tiles/2000/2000_07/']
rows=[]
for rel in paths:
    url=root+rel
    try:
        with requests.get(url,timeout=(12,25),stream=True) as r:
            data=next(r.iter_content(65536),b'');h=Links();h.feed(data.decode(errors='replace'))
            rec=dict(url=url,final_url=r.url,status=r.status_code,content_type=r.headers.get('content-type'),links=h.links[:25],tiff=data[:4].hex(),title=re.findall(r'<title[^>]*>(.*?)</title>',data.decode(errors='replace'),flags=re.I|re.S)[:1])
    except Exception as e:rec=dict(url=url,error=repr(e))
    rows.append(rec);print('JRC_HISTORY_DIAG '+json.dumps(rec),flush=True)
o=Path('jrc_diagnostic');o.mkdir(exist_ok=True);(o/'receipt.json').write_text(json.dumps(rows,indent=2))
