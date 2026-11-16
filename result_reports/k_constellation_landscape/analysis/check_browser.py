from pathlib import Path
import json
from playwright.sync_api import sync_playwright
R=Path(__file__).resolve().parents[1]
errs=[];checks=[]
with sync_playwright() as p:
 b=p.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader'])
 page=b.new_page(viewport={'width':1600,'height':1100},device_scale_factor=1)
 page.on('pageerror',lambda e:errs.append(str(e)))
 page.set_content((R/'K_Constellation_Explorer.html').read_text(),wait_until='load')
 page.wait_for_timeout(2500)
 checks.append({'state':'default four','table_rows':page.locator('#strips tbody tr').count(),'plot_points':page.evaluate('document.getElementById("space").data.find(t=>t.name==="models").x.length')})
 page.select_option('#subset','all');page.wait_for_timeout(600)
 checks.append({'state':'all twenty','table_rows':page.locator('#strips tbody tr').count(),'plot_points':page.evaluate('document.getElementById("space").data.find(t=>t.name==="models").x.length')})
 page.select_option('#feature','Tau_decay_s');page.select_option('#colour','feature');page.wait_for_timeout(600)
 checks.append({'state':'tau table','grey_squares':page.locator('td.grey').count()})
 page.screenshot(path=str(R/'figures/interactive_preview.png'),full_page=True)
 page.select_option('#kind','sustained');page.wait_for_timeout(300)
 checks.append({'state':'sustained tau missing','epsilon':page.locator('#eps').input_value(),'grey_squares':page.locator('td.grey').count()})
 page.select_option('#feature','Ko_end_mM');page.select_option('#form','generic_7200s');page.wait_for_timeout(300)
 checks.append({'state':'generic sustained endpoints','grey_squares':page.locator('td.grey').count()})
 page.select_option('#order','response_row_order');page.locator('[data-mid="D3"]').click();page.wait_for_timeout(300)
 checks.append({'state':'clicked D3','detail_contains_D3':page.locator('#detail').inner_text().startswith('D3:')})
 b.close()
report={'page_errors':errs,'checks':checks}
(R/'BROWSER_CHECKS.json').write_text(json.dumps(report,indent=2))
assert not errs,errs
assert checks[0]['table_rows']==4 and checks[1]['table_rows']==20
assert checks[2]['grey_squares']==18 and checks[3]['grey_squares']==100
assert checks[4]['grey_squares']==0 and checks[5]['detail_contains_D3']
print(json.dumps(report,indent=2))
