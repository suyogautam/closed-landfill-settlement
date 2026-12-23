src=open('model.py').read().split("pickle.dump")[0].split("for nm,a in {'C only'")[0];exec(src)
print('blur,te,sw,L,LT -> r,b,rcore,bcore,pos')
for a in ((36,2,.7,60,60),(36,2,.6,120,60),(36,2,.7,120,60),(36,2,1.,30,60),(36,2,.7,60,120),(36,1.5,.7,60,60),(36,2.4,.7,60,60),(53,2,.7,60,60)):
    print(a,np.round(np.mean([summ(inside(*a)) for _ in range(30)],0),2)[:5])
print('blur+te2 only b',np.mean([summ(inside(36,2,0))[1] for _ in range(30)]))
