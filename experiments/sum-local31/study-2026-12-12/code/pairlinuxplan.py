from cert48plan import panel,inputs,json
if __name__=="__main__":
    cfg=json.load(open('results/common48/plan.json'))
    d={'local':cfg['methods']['local'],'Gurobi':'Gurobi','GUAVA':'GUAVA'}
    panel(inputs('common48'),d,120.,81000187,240589021,'pairlinux','common48')
