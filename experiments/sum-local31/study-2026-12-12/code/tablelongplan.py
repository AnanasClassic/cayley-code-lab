from horizons import reproduce
def arms():
    return dict(paid='y-1-1-3-48-3-1-6-3-19-1-1-135-58-4',
                native='b-3-1-6-3-19-1-1-135-58-4',direct='b-3-0-5-5-19-1-1-100-50-4',
                low='y-1-0-3-48-3-1-6-3-19-1-1-135-58-4')
if __name__=="__main__":reproduce("tablelong","tablehold",arms(),120,541245944)
