"""Source acquisition block submitted to Deepnote, not executed: quota rejection.
Run only in a network-enabled environment. Does not fabricate a successful fetch.
"""
import urllib.request, zipfile, io, hashlib, json
urls = {
 "2025_zip": "https://www.repository.cam.ac.uk/bitstreams/c84a27b2-1cac-41c5-b92b-a9b8a81f3787/download",
 "2026_datacite": "https://api.datacite.org/dois/10.17863/CAM.134561",
 "2026_doi": "https://doi.org/10.17863/CAM.134561",
}
for key,url in urls.items():
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=12) as r:
   b=r.read(20_000_000)
   print(key,r.status,r.geturl(),r.headers.get("Content-Type"),len(b),hashlib.sha256(b).hexdigest())
   if zipfile.is_zipfile(io.BytesIO(b)):
    z=zipfile.ZipFile(io.BytesIO(b)); print("ZIP files:",z.namelist())
    open("PublicDataSummary.zip","wb").write(b)
    for n in z.namelist():
     if "readme" in n.lower() and z.getinfo(n).file_size < 100000:
      print(n,z.read(n).decode("utf-8",errors="replace")[:5000])
   elif key=="2026_datacite":
    d=json.loads(b)["data"]["attributes"];print("repository URL:",d.get("url"))
 except Exception as e: print(key,type(e).__name__,str(e))
