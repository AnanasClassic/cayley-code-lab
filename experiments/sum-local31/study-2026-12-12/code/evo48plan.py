from commonspec import *
if __name__=="__main__":
    H=inputs("common48")
    params=json.load(open('results/common48/plan.json'))
    assert params['seeds']==[81000187,81000188]
    arms=dict(local=params['methods']['local'],rnd="rnd",fresh="fresh",inc="inc")
    schedule("evo48",H,arms,params['seconds'],params['seeds'],2,9218401)
