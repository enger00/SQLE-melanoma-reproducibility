from pathlib import Path
import urllib.request,zipfile
O=Path('phase_2/resources')
try:
 urllib.request.urlretrieve('https://codeload.github.com/dviraran/xCell/zip/refs/heads/master',O/'xCell.zip')
 with zipfile.ZipFile(O/'xCell.zip') as z:z.extractall(O)
 print('xCell saved')
except Exception as e:print(e)
